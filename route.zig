const std = @import("std");
const math = @import("fortran.zig");
const limit = 64;
const inf = std.math.maxInt(i32);

fn swap(i: usize, target: usize) usize {
    return if (i == target) 0 else if (i == 0) target else i;
}

// Positive edges make the recovered path strictly descend in distance.
fn route(cost: []const i32, entry: []const i32, target: usize, path: []i32, total: *i32) !usize {
    const n = entry.len;
    if (n == 0 or n > limit or cost.len != n * n or target >= n or path.len < n) return error.Invalid;
    var reversed: [limit * limit]i32 = undefined;
    var distance: [limit]i32 = undefined;
    for (entry, 0..) |start, i| {
        if (start < -1 or start > (inf - 1) / n) return error.Invalid;
        for (0..n) |j| {
            const w = cost[i * n + j];
            if (w < -1 or w > (inf - 1) / n or (i == j) != (w == 0)) return error.Invalid;
            // Reverse a row-major graph into column-major, with the destination first.
            reversed[swap(i, target) * n + swap(j, target)] = if (w == -1) inf else w;
        }
    }
    math.distances(@intCast(n), &reversed, &distance);
    var best: i32 = inf;
    var node: usize = 0;
    for (entry, 0..) |start, i| {
        const d = distance[swap(i, target)];
        if (start >= 0 and d != inf and start + d < best) {
            best = start + d;
            node = i;
        }
    }
    if (best == inf) return error.NoPath;
    for (0..n) |step| {
        path[step] = @intCast(node);
        if (node == target) {
            total.* = best;
            return step + 1;
        }
        const d = distance[swap(node, target)];
        for (0..n) |j| {
            const w = cost[node * n + j];
            if (w > 0 and d - w == distance[swap(j, target)]) {
                node = j;
                break;
            }
        } else return error.NoPath;
    }
    return error.NoPath;
}

export fn fapo_route_v1(n: c_int, costs: ?[*]const i32, cells: c_int, starts: ?[*]const i32, goal: c_int, path: ?[*]i32, capacity: c_int, length: ?*c_int, total: ?*i32) c_int {
    if (n < 1 or n > limit or cells != n * n or capacity < n or goal < 0 or goal >= n) return -1;
    const size: usize = @intCast(n);
    const out = length orelse return -1;
    const count = route((costs orelse return -1)[0 .. size * size], (starts orelse return -1)[0..size], @intCast(goal), (path orelse return -1)[0..size], total orelse return -1) catch |err| return switch (err) {
        error.NoPath => -2,
        error.Invalid => -1,
    };
    out.* = @intCast(count);
    return 0;
}
