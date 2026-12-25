#!/usr/bin/env bash
# Runs the SQL tests of the extension in a throw-away PostgreSQL cluster.
#
#   pg/test/run.sh             compare with pg/test/expected
#   pg/test/run.sh --accept    write the output as the new expectation
#   pg/test/run.sh --keep CMD  start the cluster, run CMD (PGHOST and
#                              PGDATABASE set), stop it
#
# Needs PostgreSQL 18 on PATH (`pixi run test` in pg/ provides it) and the
# extension built into zig-out/pg (`zig build pg -Dpg-config=...`). The
# cluster lives in work/pgtest, listens on a Unix socket only (in a temporary
# directory), and is removed afterwards.
set -euo pipefail

root="$(cd "$(dirname "$0")/../.." && pwd)"
here="$root/pg/test"
prefix="$root/zig-out/pg"
cluster="$root/work/pgtest"

if [[ ! -f "$prefix/share/extension/zchem.control" ]]; then
    echo "extension not built: run zig build pg -Dpg-config=\$(which pg_config)" >&2
    exit 2
fi

stop_postmaster() {
    local data_dir="$1"
    if [[ ! -f "$data_dir/postmaster.pid" ]]; then
        return
    fi
    local pid
    pid="$(head -n 1 "$data_dir/postmaster.pid" 2>/dev/null || true)"
    pg_ctl -D "$data_dir" -m fast -t 10 stop >/dev/null 2>&1 \
        || pg_ctl -D "$data_dir" -m immediate -t 10 stop >/dev/null 2>&1 \
        || true
    # A backend crash can leave recovery wedged so pg_ctl fails; do not
    # delete postmaster.pid while the postmaster is still alive.
    if [[ -n "$pid" ]] && kill -0 "$pid" 2>/dev/null; then
        kill -KILL "$pid" 2>/dev/null || true
        for _ in 1 2 3 4 5 6 7 8 9 10; do
            kill -0 "$pid" 2>/dev/null || break
            sleep 0.1
        done
    fi
}

# The directory is this script's own; a left-over server is stopped first.
stop_postmaster "$cluster/data"
rm -rf "$cluster"
mkdir -p "$cluster"
# A Unix socket path is limited to about 100 bytes, less than a deep
# checkout leaves: the socket gets a short directory of its own.
socket="$(mktemp -d "${TMPDIR:-/tmp}/zchem-pg.XXXXXX")"
initdb -D "$cluster/data" -U postgres --auth=trust --no-sync --locale=C --encoding=UTF8 >/dev/null

cat >> "$cluster/data/postgresql.conf" <<CONF
listen_addresses = ''
unix_socket_directories = '$socket'
extension_control_path = '$prefix/share:\$system'
dynamic_library_path = '$prefix/lib:\$libdir'
fsync = off
max_parallel_workers_per_gather = 2
CONF

pg_ctl -D "$cluster/data" -l "$cluster/log" -w start >/dev/null
stopped=0
stop() {
    [[ $stopped == 1 ]] && return
    stopped=1
    stop_postmaster "$cluster/data"
    rm -rf "$cluster"
    rmdir "$socket" 2>/dev/null || true
}
trap stop EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

export PGHOST="$socket" PGUSER=postgres PGDATABASE=postgres

if [[ "${1:-}" == "--keep" ]]; then
    shift
    psql -X -q -c "CREATE EXTENSION zchem"
    "$@"
    exit $?
fi

accept=0
[[ "${1:-}" == "--accept" ]] && accept=1
failed=0
mkdir -p "$cluster/out"
for file in "$here"/sql/*.sql; do
    name="$(basename "$file" .sql)"
    psql -X -q -c "CREATE DATABASE test_$name"
    # Like pg_regress: statements echoed, errors part of the output.
    psql -X -a -q -d "test_$name" -v VERBOSITY=terse -v data="$root/src/testdata" < "$file" \
        > "$cluster/out/$name.out" 2>&1 || true
    if [[ $accept == 1 ]]; then
        cp "$cluster/out/$name.out" "$here/expected/$name.out"
        echo "accepted $name"
    elif diff -u "$here/expected/$name.out" "$cluster/out/$name.out" > "$cluster/out/$name.diff"; then
        echo "ok      $name"
    else
        echo "FAILED  $name"
        cat "$cluster/out/$name.diff"
        failed=1
    fi
done
if [[ $failed == 1 ]]; then
    echo "--- server log ---"
    tail -20 "$cluster/log"
fi
exit $failed
