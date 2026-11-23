//! Structure drawings as SVG.
//!
//! `write` draws a molecule as a skeletal formula: carbon atoms are the
//! unlabelled corners, heteroatoms are labelled with their hydrogens and
//! charge, double bonds are drawn from a Kekule structure, and tetrahedral
//! stereo is shown with wedges chosen the same way the Molfile writer
//! chooses them. A molecule without 2D coordinates is laid out first
//! (`depict.compute2DCoords`); the molecule itself is not changed.
//!
//! The output is a self-contained `<svg>` element without external fonts or
//! style sheets, so it can be written to a file or put into HTML as is.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const element = @import("element.zig");
const depict = @import("depict.zig");
const kekulize = @import("kekulize.zig");
const valence = @import("valence.zig");
const coord_stereo = @import("coord_stereo.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const BondIdx = mol_mod.BondIdx;
const Wedge = coord_stereo.Wedge;

pub const Options = struct {
    /// Length of an average bond, in pixels.
    bond_length: f64 = 36,
    /// Empty margin around the drawing, in pixels.
    padding: f64 = 14,
    /// Height of the atom labels. Defaults to 0.4 bond lengths.
    font_size: ?f64 = null,
    /// Width of a bond line. Defaults to 0.045 bond lengths.
    line_width: ?f64 = null,
    /// Colour heteroatom labels by element. Otherwise everything is drawn
    /// in `color`.
    element_colors: bool = true,
    /// Colour of bonds and of labels without a colour of their own. Any CSS
    /// colour; `currentColor` makes the drawing follow the text colour of
    /// the page it is put in.
    color: []const u8 = "#1a1a1a",
    /// Fill of the whole drawing; null leaves it transparent.
    background: ?[]const u8 = null,
    /// Atoms to mark, with the bonds between them: a substructure match.
    highlight_atoms: []const AtomIdx = &.{},
    highlight_color: []const u8 = "#ffd24a",
    /// Label terminal carbon atoms (`CH3`) as well.
    label_terminal_carbons: bool = false,
};

const Point = struct {
    x: f64,
    y: f64,

    fn sub(a: Point, b: Point) Point {
        return .{ .x = a.x - b.x, .y = a.y - b.y };
    }
    fn add(a: Point, b: Point) Point {
        return .{ .x = a.x + b.x, .y = a.y + b.y };
    }
    fn scale(a: Point, f: f64) Point {
        return .{ .x = a.x * f, .y = a.y * f };
    }
    fn len(a: Point) f64 {
        return @sqrt(a.x * a.x + a.y * a.y);
    }
    fn unit(a: Point) Point {
        const l = a.len();
        return if (l < 1e-9) .{ .x = 1, .y = 0 } else a.scale(1 / l);
    }
    /// Rotated a quarter turn.
    fn normal(a: Point) Point {
        return .{ .x = -a.y, .y = a.x };
    }
};

fn elementColor(atomic_num: u8) ?[]const u8 {
    return switch (atomic_num) {
        7 => "#2b4fd8",
        8 => "#d6291f",
        9, 17 => "#1e8c2b",
        15 => "#d1690a",
        16 => "#a8820a",
        35 => "#8f2a1c",
        53 => "#6a1fa3",
        5 => "#b0603a",
        else => null,
    };
}

const Label = struct {
    symbol: []const u8,
    hydrogens: u8,
    charge: i8,
    isotope: u16,
    radicals: u8,
    atom_map: u32,
    /// Hydrogens are written before the symbol (`H2N`).
    hydrogens_left: bool,
    color: []const u8,
    /// Distance from the atom at which bonds stop.
    radius: f64,
};

const Drawing = struct {
    arena: Allocator,
    options: Options,
    mol: *const Mol,
    /// Kekule structure of `mol`, for bond orders.
    kekule: *const Mol,
    pos: []Point,
    labels: []?Label,
    wedges: []Wedge,
    /// The wedge's narrow end is `end`, not `begin`.
    reversed: []bool,
    font: f64,
    stroke: f64,
    out: std.ArrayList(u8) = .empty,

    fn print(self: *Drawing, comptime fmt: []const u8, args: anytype) Allocator.Error!void {
        try self.out.print(self.arena, fmt, args);
    }

    /// End of a bond at `atom`, pulled back from a label.
    fn bondEnd(self: *const Drawing, atom: AtomIdx, towards: AtomIdx) Point {
        const p = self.pos[atom];
        const label = self.labels[atom] orelse return p;
        const dir = self.pos[towards].sub(p);
        const room = dir.len() * 0.45;
        return p.add(dir.unit().scale(@min(label.radius, room)));
    }

    fn line(self: *Drawing, a: Point, b: Point, extra: []const u8) Allocator.Error!void {
        try self.print("<line x1=\"{d:.2}\" y1=\"{d:.2}\" x2=\"{d:.2}\" y2=\"{d:.2}\"{s}/>\n", .{ a.x, a.y, b.x, b.y, extra });
    }

    /// The side of bond `bi` its second line goes to: towards the centre of
    /// the smallest ring through it, else towards the more substituted side.
    /// Null for a bond that is drawn as two lines around its axis.
    fn doubleBondSide(self: *Drawing, bi: BondIdx) Allocator.Error!?f64 {
        const mol = self.mol;
        const bond = mol.bonds.items[bi];
        const a = self.pos[bond.begin];
        const b = self.pos[bond.end];
        const n = b.sub(a).unit().normal();
        const mid = a.add(b).scale(0.5);

        const info = try @constCast(mol).ringInfo();
        var best: ?usize = null;
        for (info.bond_rings, 0..) |ring, r| {
            if (std.mem.indexOfScalar(BondIdx, ring, bi) == null) continue;
            if (best == null or ring.len < info.bond_rings[best.?].len) best = r;
        }
        if (best) |r| {
            var centre: Point = .{ .x = 0, .y = 0 };
            const atoms = info.atom_rings[r];
            for (atoms) |atom| centre = centre.add(self.pos[atom]);
            centre = centre.scale(1 / @as(f64, @floatFromInt(atoms.len)));
            const d = centre.sub(mid);
            return if (d.x * n.x + d.y * n.y >= 0) 1 else -1;
        }

        // A chain: beside the bond where the neighbours are, around it when
        // one end has none (C=O) or when they balance.
        var balance: f64 = 0;
        var substituents: usize = 0;
        for ([_]AtomIdx{ bond.begin, bond.end }) |atom| {
            for (mol.bondsOf(atom)) |other| {
                if (other == bi) continue;
                substituents += 1;
                const d = self.pos[mol.neighbor(atom, other)].sub(mid);
                balance += std.math.sign(d.x * n.x + d.y * n.y);
            }
        }
        if (mol.degree(bond.begin) == 1 or mol.degree(bond.end) == 1 or substituents == 0) return null;
        if (balance == 0) return null;
        return if (balance > 0) 1 else -1;
    }

    fn drawBond(self: *Drawing, bi: BondIdx) Allocator.Error!void {
        const bond = self.kekule.bonds.items[bi];
        const a = self.bondEnd(bond.begin, bond.end);
        const b = self.bondEnd(bond.end, bond.begin);
        const dir = b.sub(a).unit();
        const n = dir.normal();
        const gap = self.options.bond_length * 0.12;

        switch (self.wedges[bi]) {
            .none => {},
            .up, .down, .either => |wedge| {
                const narrow = if (self.reversed[bi]) b else a;
                const wide = if (self.reversed[bi]) a else b;
                return self.drawWedge(narrow, wide, wedge);
            },
        }

        switch (bond.order) {
            .single => try self.line(a, b, ""),
            .zero => try self.line(a, b, " stroke-dasharray=\"1 4\""),
            .dative => {
                try self.line(a, b, "");
                const tip = b;
                const back = b.sub(dir.scale(gap * 2.2));
                try self.print("<polygon points=\"{d:.2},{d:.2} {d:.2},{d:.2} {d:.2},{d:.2}\" stroke=\"none\"/>\n", .{
                    tip.x,                    tip.y,
                    back.x + n.x * gap * 0.9, back.y + n.y * gap * 0.9,
                    back.x - n.x * gap * 0.9, back.y - n.y * gap * 0.9,
                });
            },
            .double, .aromatic => {
                const dash: []const u8 = if (bond.order == .aromatic) " stroke-dasharray=\"4 3\"" else "";
                if (try self.doubleBondSide(bi)) |side| {
                    // The second line is shorter, as in a ring drawing.
                    const trim = dir.scale(gap * 1.1);
                    const shift = n.scale(side * gap * 1.6);
                    const a_inner = if (self.labels[bond.begin] == null) a.add(trim) else a;
                    const b_inner = if (self.labels[bond.end] == null) b.sub(trim) else b;
                    try self.line(a, b, "");
                    try self.line(a_inner.add(shift), b_inner.add(shift), dash);
                } else {
                    const shift = n.scale(gap * 0.8);
                    try self.line(a.add(shift), b.add(shift), "");
                    try self.line(a.sub(shift), b.sub(shift), dash);
                }
            },
            .triple, .quadruple => {
                const shift = n.scale(gap * 1.5);
                try self.line(a, b, "");
                try self.line(a.add(shift), b.add(shift), "");
                try self.line(a.sub(shift), b.sub(shift), "");
                if (bond.order == .quadruple) try self.line(a.add(shift.scale(2)), b.add(shift.scale(2)), "");
            },
        }
    }

    fn drawWedge(self: *Drawing, narrow: Point, wide: Point, wedge: Wedge) Allocator.Error!void {
        const dir = wide.sub(narrow);
        const n = dir.unit().normal();
        const half = self.options.bond_length * 0.085;
        switch (wedge) {
            .up => try self.print("<polygon points=\"{d:.2},{d:.2} {d:.2},{d:.2} {d:.2},{d:.2}\" stroke-linejoin=\"round\"/>\n", .{
                narrow.x,            narrow.y,
                wide.x + n.x * half, wide.y + n.y * half,
                wide.x - n.x * half, wide.y - n.y * half,
            }),
            .down => {
                const steps: usize = @max(4, @as(usize, @intFromFloat(dir.len() / (self.stroke * 2.4))));
                for (1..steps + 1) |i| {
                    const t = @as(f64, @floatFromInt(i)) / @as(f64, @floatFromInt(steps));
                    const p = narrow.add(dir.scale(t));
                    const w = n.scale(half * t);
                    try self.line(p.add(w), p.sub(w), "");
                }
            },
            .either => {
                // A wavy line: the configuration is not known.
                const steps: usize = 8;
                try self.out.appendSlice(self.arena, "<polyline fill=\"none\" points=\"");
                for (0..steps + 1) |i| {
                    const t = @as(f64, @floatFromInt(i)) / @as(f64, @floatFromInt(steps));
                    const p = narrow.add(dir.scale(t));
                    const side: f64 = if (i % 2 == 0) 1 else -1;
                    const w = n.scale(half * side * @as(f64, if (i == 0) 0 else 1));
                    try self.print("{d:.2},{d:.2} ", .{ p.x + w.x, p.y + w.y });
                }
                try self.out.appendSlice(self.arena, "\"/>\n");
            },
            .none => unreachable,
        }
    }

    fn drawLabel(self: *Drawing, atom: AtomIdx) Allocator.Error!void {
        const label = self.labels[atom] orelse return;
        const p = self.pos[atom];
        const small = self.font * 0.7;
        // The symbol is centred on the atom; whatever else is written
        // extends away from the bonds.
        const symbol_width = self.font * 0.62 * @as(f64, @floatFromInt(label.symbol.len));
        const anchor: []const u8 = if (label.hydrogens_left) "end" else "start";
        const x = if (label.hydrogens_left) p.x + symbol_width / 2 else p.x - symbol_width / 2;
        try self.print("<text x=\"{d:.2}\" y=\"{d:.2}\" text-anchor=\"{s}\" fill=\"{s}\">", .{ x, p.y + self.font * 0.36, anchor, label.color });

        if (label.hydrogens_left) try self.hydrogens(label.hydrogens, small);
        if (label.isotope != 0) {
            try self.print("<tspan font-size=\"{d:.1}\" dy=\"{d:.1}\">{d}</tspan><tspan dy=\"{d:.1}\">", .{ small, -self.font * 0.38, label.isotope, self.font * 0.38 });
            try self.appendEscaped(label.symbol);
            try self.out.appendSlice(self.arena, "</tspan>");
        } else {
            try self.appendEscaped(label.symbol);
        }
        if (!label.hydrogens_left) try self.hydrogens(label.hydrogens, small);

        if (label.charge != 0 or label.radicals != 0) {
            try self.print("<tspan font-size=\"{d:.1}\" dy=\"{d:.1}\">", .{ small, -self.font * 0.38 });
            for (0..label.radicals) |_| try self.out.appendSlice(self.arena, "\u{2022}");
            const magnitude = @abs(@as(i16, label.charge));
            if (magnitude > 1) try self.print("{d}", .{magnitude});
            if (label.charge > 0) try self.out.append(self.arena, '+');
            if (label.charge < 0) try self.out.appendSlice(self.arena, "\u{2212}");
            try self.out.appendSlice(self.arena, "</tspan>");
        }
        try self.out.appendSlice(self.arena, "</text>\n");

        if (label.atom_map != 0) {
            try self.print("<text x=\"{d:.2}\" y=\"{d:.2}\" font-size=\"{d:.1}\" text-anchor=\"middle\" fill=\"{s}\">{d}</text>\n", .{
                p.x, p.y - self.font * 0.75, small, self.options.color, label.atom_map,
            });
        }
    }

    /// Text with the characters XML reserves escaped (atom labels are free
    /// text).
    fn appendEscaped(self: *Drawing, text: []const u8) Allocator.Error!void {
        for (text) |c| switch (c) {
            '<' => try self.out.appendSlice(self.arena, "&lt;"),
            '>' => try self.out.appendSlice(self.arena, "&gt;"),
            '&' => try self.out.appendSlice(self.arena, "&amp;"),
            '"' => try self.out.appendSlice(self.arena, "&quot;"),
            else => try self.out.append(self.arena, c),
        };
    }

    fn hydrogens(self: *Drawing, n_hydrogens: u8, small: f64) Allocator.Error!void {
        if (n_hydrogens == 0) return;
        try self.out.append(self.arena, 'H');
        if (n_hydrogens > 1) {
            try self.print("<tspan font-size=\"{d:.1}\" dy=\"{d:.1}\">{d}</tspan><tspan dy=\"{d:.1}\">\u{200B}</tspan>", .{
                small, self.font * 0.22, n_hydrogens, -self.font * 0.22,
            });
        }
    }
};

fn makeLabel(mol: *const Mol, pos: []const Point, atom: AtomIdx, options: Options, font: f64) ?Label {
    const a = mol.atoms.items[atom];
    const degree = mol.degree(atom);
    const plain_carbon = a.atomic_num == 6 and a.formal_charge == 0 and a.isotope == 0 and
        a.radical_electrons == 0 and a.atom_map == 0;
    if (plain_carbon and degree >= 2) return null;
    if (plain_carbon and degree == 1 and !options.label_terminal_carbons) return null;

    // Hydrogens go to the side the bonds do not come from.
    var pull: f64 = 0;
    for (mol.bondsOf(atom)) |bi| pull += pos[mol.neighbor(atom, bi)].x - pos[atom].x;
    // A dummy atom with a label (an abbreviation) shows the label.
    const symbol: []const u8 = if (a.atomic_num == 0) (mol.atomLabel(atom) orelse "*") else element.symbol(a.atomic_num);
    const color = if (options.element_colors) elementColor(a.atomic_num) orelse options.color else options.color;
    const radius_units: f64 = if (symbol.len > 2) 0.31 * @as(f64, @floatFromInt(symbol.len)) + 0.1 else if (symbol.len > 1) 0.78 else 0.58;
    return .{
        .symbol = symbol,
        .hydrogens = a.totalHs(),
        .charge = a.formal_charge,
        .isotope = a.isotope,
        .radicals = a.radical_electrons,
        .atom_map = a.atom_map,
        // On its own, a chalcogen or halogen is written hydrogen first (HCl,
        // H2O), anything else hydrogen last (NH3, CH4).
        .hydrogens_left = if (degree == 0) hydrogenFirst(a.atomic_num) else pull > font * 0.1,
        .color = color,
        .radius = font * radius_units,
    };
}

fn hydrogenFirst(atomic_num: u8) bool {
    return switch (atomic_num) {
        8, 16, 34, 52, 9, 17, 35, 53 => true,
        else => false,
    };
}

/// Draws the molecule and returns the SVG text, owned by the caller.
pub fn write(allocator: Allocator, given: *Mol, options: Options) Allocator.Error![]u8 {
    var arena_state = std.heap.ArenaAllocator.init(allocator);
    defer arena_state.deinit();
    const arena = arena_state.allocator();

    // A drawing needs 2D positions; a 3D geometry is not one.
    var mol = given;
    if ((given.coords == null or given.coords_3d) and given.numAtoms() > 0) {
        const drawn = try arena.create(Mol);
        drawn.* = try given.clone(arena);
        _ = try depict.compute2DCoords(arena, drawn, .{});
        mol = drawn;
    }
    const n_atoms = mol.numAtoms();
    const n_bonds = mol.numBonds();

    const kekule = try arena.create(Mol);
    kekule.* = try mol.clone(arena);
    valence.update(kekule, false, null) catch {};
    var has_aromatic = false;
    for (kekule.bonds.items) |b| has_aromatic = has_aromatic or b.order == .aromatic;
    if (has_aromatic) {
        const info = try kekule.ringInfo();
        kekulize.kekulize(arena, kekule, info) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            // Aromatic bonds no Kekule structure fits stay, and are dashed.
            error.CannotKekulize, error.AromaticOutsideRing => kekule.* = try mol.clone(arena),
        };
    }

    const wedges = try arena.alloc(Wedge, n_bonds);
    @memset(wedges, .none);
    const reversed = try arena.alloc(bool, n_bonds);
    @memset(reversed, false);
    var chiral = false;
    for (mol.atoms.items) |a| chiral = chiral or a.chiral_tag != .none;
    if (chiral and mol.coords != null) _ = try coord_stereo.wedgesFromChiralTags(mol, wedges, reversed);

    // Scale so that the typical bond has the requested length; flip y,
    // which points down in SVG.
    const pos = try arena.alloc(Point, n_atoms);
    var scale: f64 = options.bond_length;
    if (mol.coords) |coords| {
        var total: f64 = 0;
        for (mol.bonds.items) |b| {
            const dx = coords[b.begin][0] - coords[b.end][0];
            const dy = coords[b.begin][1] - coords[b.end][1];
            total += @sqrt(dx * dx + dy * dy);
        }
        if (n_bonds > 0 and total > 1e-9) scale = options.bond_length * @as(f64, @floatFromInt(n_bonds)) / total;
        for (coords, pos) |c, *p| p.* = .{ .x = c[0] * scale, .y = -c[1] * scale };
    }

    const font = options.font_size orelse options.bond_length * 0.4;
    const stroke = options.line_width orelse options.bond_length * 0.045;
    const labels = try arena.alloc(?Label, n_atoms);
    for (labels, 0..) |*l, i| l.* = makeLabel(mol, pos, @intCast(i), options, font);

    // Bounding box: the atoms, plus room for the labels.
    var min: Point = .{ .x = 0, .y = 0 };
    var max: Point = .{ .x = 0, .y = 0 };
    for (pos, labels, 0..) |p, label, i| {
        var left: f64 = 0;
        var right: f64 = 0;
        var up: f64 = 0;
        var down: f64 = 0;
        if (label) |l| {
            const extra = font * 0.62 * (@as(f64, @floatFromInt(l.symbol.len)) / 2 +
                @as(f64, if (l.hydrogens > 1) 1.6 else if (l.hydrogens == 1) 1 else 0) +
                @as(f64, if (l.charge != 0 or l.radicals != 0) 1.2 else 0) +
                @as(f64, if (l.isotope != 0) 1.4 else 0));
            const near = font * 0.62 * @as(f64, @floatFromInt(l.symbol.len)) / 2 + font * (if (l.isotope != 0) @as(f64, 1.0) else 0.1);
            left = if (l.hydrogens_left) extra else near;
            right = if (l.hydrogens_left) near + font * 0.8 else extra;
            up = font * (if (l.atom_map != 0) @as(f64, 1.4) else 0.75);
            down = font * 0.6;
        }
        const lo: Point = .{ .x = p.x - left, .y = p.y - up };
        const hi: Point = .{ .x = p.x + right, .y = p.y + down };
        if (i == 0) {
            min = lo;
            max = hi;
        } else {
            min = .{ .x = @min(min.x, lo.x), .y = @min(min.y, lo.y) };
            max = .{ .x = @max(max.x, hi.x), .y = @max(max.y, hi.y) };
        }
    }
    const pad = options.padding;
    const width = max.x - min.x + 2 * pad;
    const height = max.y - min.y + 2 * pad;
    for (pos) |*p| p.* = .{ .x = p.x - min.x + pad, .y = p.y - min.y + pad };

    var d: Drawing = .{
        .arena = arena,
        .options = options,
        .mol = mol,
        .kekule = kekule,
        .pos = pos,
        .labels = labels,
        .wedges = wedges,
        .reversed = reversed,
        .font = font,
        .stroke = stroke,
    };
    try d.print("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{d:.0}\" height=\"{d:.0}\" viewBox=\"0 0 {d:.2} {d:.2}\">\n", .{
        @ceil(width), @ceil(height), width, height,
    });
    if (options.background) |fill| try d.print("<rect width=\"100%\" height=\"100%\" fill=\"{s}\"/>\n", .{fill});

    if (options.highlight_atoms.len != 0) {
        const marked = try arena.alloc(bool, n_atoms);
        @memset(marked, false);
        for (options.highlight_atoms) |atom| {
            if (atom < n_atoms) marked[atom] = true;
        }
        try d.print("<g stroke=\"{s}\" fill=\"{s}\" stroke-width=\"{d:.2}\" stroke-linecap=\"round\">\n", .{
            options.highlight_color, options.highlight_color, options.bond_length * 0.36,
        });
        for (mol.bonds.items) |b| {
            if (marked[b.begin] and marked[b.end]) try d.line(pos[b.begin], pos[b.end], "");
        }
        for (pos, marked) |p, on| {
            if (on) try d.print("<circle cx=\"{d:.2}\" cy=\"{d:.2}\" r=\"{d:.2}\" stroke=\"none\"/>\n", .{ p.x, p.y, options.bond_length * 0.22 });
        }
        try d.out.appendSlice(arena, "</g>\n");
    }

    try d.print("<g stroke=\"{s}\" fill=\"{s}\" stroke-width=\"{d:.2}\" stroke-linecap=\"round\">\n", .{ options.color, options.color, stroke });
    for (0..n_bonds) |bi| try d.drawBond(@intCast(bi));
    try d.out.appendSlice(arena, "</g>\n");

    try d.print("<g font-family=\"Helvetica, Arial, sans-serif\" font-size=\"{d:.1}\">\n", .{font});
    for (0..n_atoms) |i| try d.drawLabel(@intCast(i));
    try d.out.appendSlice(arena, "</g>\n</svg>\n");

    return allocator.dupe(u8, d.out.items);
}

const testing = std.testing;
const root = @import("root.zig");

fn draw(smiles: []const u8, options: Options) ![]u8 {
    var mol = try root.parseSmiles(testing.allocator, smiles, .{});
    defer mol.deinit();
    return write(testing.allocator, &mol, options);
}

fn count(haystack: []const u8, needle: []const u8) usize {
    return std.mem.count(u8, haystack, needle);
}

test "a drawing has a line per bond line and a label per heteroatom" {
    const svg = try draw("CC(=O)Oc1ccccc1C(=O)O", .{});
    defer testing.allocator.free(svg);
    try testing.expect(std.mem.startsWith(u8, svg, "<svg xmlns=\"http://www.w3.org/2000/svg\""));
    try testing.expect(std.mem.endsWith(u8, svg, "</svg>\n"));
    // 13 bonds, five of them double (two C=O, three in the ring).
    try testing.expectEqual(@as(usize, 18), count(svg, "<line "));
    // Four oxygens, one of them with a hydrogen; no carbon is labelled.
    try testing.expectEqual(@as(usize, 4), count(svg, "<text "));
    try testing.expectEqual(@as(usize, 1), count(svg, ">OH<") + count(svg, ">HO<"));
    try testing.expectEqual(@as(usize, 0), count(svg, "NaN"));
}

test "the molecule is not changed, with or without coordinates" {
    var mol = try root.parseSmiles(testing.allocator, "C[C@H](N)C(=O)O", .{});
    defer mol.deinit();
    const svg = try write(testing.allocator, &mol, .{});
    defer testing.allocator.free(svg);
    try testing.expectEqual(@as(?[]mol_mod.Coord, null), mol.coords);
    // One stereocentre: one wedge, solid (a polygon) or hashed (extra lines).
    try testing.expect(count(svg, "<polygon ") == 1 or count(svg, "<line ") > 6);

    _ = try depict.compute2DCoords(testing.allocator, &mol, .{});
    const again = try write(testing.allocator, &mol, .{});
    defer testing.allocator.free(again);
    try testing.expectEqualStrings(svg, again);
}

test "labels carry hydrogens, charges, isotopes and radicals" {
    const svg = try draw("[NH3+]CC(=O)[O-].[13CH4].[CH3].[Na+]", .{});
    defer testing.allocator.free(svg);
    try testing.expect(count(svg, "H<tspan") >= 2); // H3 and H4
    try testing.expect(count(svg, ">+</tspan>") == 2);
    try testing.expect(count(svg, "\u{2212}</tspan>") == 1);
    try testing.expect(count(svg, ">13</tspan>") == 1);
    try testing.expect(count(svg, "\u{2022}") == 1);
    try testing.expect(count(svg, ">Na<") == 1);

    const acid = try draw("Cl.O.N", .{});
    defer testing.allocator.free(acid);
    try testing.expect(count(acid, ">HCl<") == 1 and count(acid, ">NH<tspan") == 1);
    try testing.expect(count(acid, ">H<tspan") == 1); // H2O
}

test "options: monochrome, background, highlight, empty molecule" {
    const plain = try draw("CCO", .{ .element_colors = false, .color = "currentColor", .background = "#fff" });
    defer testing.allocator.free(plain);
    try testing.expectEqual(@as(usize, 0), count(plain, "#d6291f"));
    try testing.expect(count(plain, "<rect ") == 1);

    const marked = try draw("CCO", .{ .highlight_atoms = &.{ 1, 2 } });
    defer testing.allocator.free(marked);
    try testing.expectEqual(@as(usize, 2), count(marked, "<circle "));
    try testing.expectEqual(@as(usize, 3), count(marked, "<line ")); // one highlight, two bonds

    const empty = try draw("", .{});
    defer testing.allocator.free(empty);
    try testing.expect(std.mem.endsWith(u8, empty, "</svg>\n"));
}

test "every kind of bond can be drawn" {
    const svg = try draw("C#CC=C/C=C/N.[NH3]->[Cu].c1ccccc1", .{});
    defer testing.allocator.free(svg);
    try testing.expect(count(svg, "<polygon ") == 1); // the arrow head
    try testing.expectEqual(@as(usize, 0), count(svg, "NaN"));
}
