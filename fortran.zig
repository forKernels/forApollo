// Public Layer-2 Zig export from the prebuilt forMath utils pack.
pub const distances = @extern(*const fn (c_int, [*]const i32, [*]i32) callconv(.c) void, .{ .name = "fm_dijkstra" });
