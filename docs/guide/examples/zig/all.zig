//! Every example of the guide, so that `zig build test-guide` runs them.
//! Written by `scripts/check_guide.py --update`.

test {
    _ = @import("datasets_basic.zig");
    _ = @import("descriptors_3d_more.zig");
    _ = @import("descriptors_basic.zig");
    _ = @import("descriptors_lists.zig");
    _ = @import("drawing_basic.zig");
    _ = @import("drawing_reaction_align.zig");
    _ = @import("first_steps.zig");
    _ = @import("fp_basic.zig");
    _ = @import("fp_collections.zig");
    _ = @import("fp_more.zig");
    _ = @import("fragments_enumeration.zig");
    _ = @import("fragments_scaffolds.zig");
    _ = @import("fragments_series.zig");
    _ = @import("io_formats.zig");
    _ = @import("io_more.zig");
    _ = @import("library_api.zig");
    _ = @import("models_basic.zig");
    _ = @import("ms_formula.zig");
    _ = @import("parallel_pool.zig");
    _ = @import("pharm_basic.zig");
    _ = @import("reactions_run.zig");
    _ = @import("search_basic.zig");
    _ = @import("search_filters.zig");
    _ = @import("search_more.zig");
    _ = @import("search_variants.zig");
    _ = @import("standardize_parents.zig");
    _ = @import("standardize_tautomers.zig");
    _ = @import("stereo_axial.zig");
    _ = @import("stereo_canonical.zig");
    _ = @import("structure_more.zig");
    _ = @import("threed_compare.zig");
    _ = @import("threed_embed.zig");
    _ = @import("threed_more.zig");
}
