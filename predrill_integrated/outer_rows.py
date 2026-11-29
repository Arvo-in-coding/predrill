"""Place two outer rows of a four-row pre-drill plan against GND corridors."""
from __future__ import annotations

from collections import defaultdict
from copy import deepcopy
from dataclasses import dataclass
from heapq import heappop, heappush
from itertools import pairwise
from math import floor, hypot, isfinite

from shapely.affinity import translate
from shapely.geometry import LineString, Point, Polygon


MODE = "outer_rows_to_keepin_v1"
ROLES = ("low_outer", "low_inner", "high_inner", "high_outer")


class InvalidPlan(ValueError):
    def __init__(self, code, item_id, message):
        super().__init__(message)
        self.code = code
        self.item_id = item_id


def require(condition, code, item_id, message):
    if not condition:
        raise InvalidPlan(code, item_id, message)


def number(value, *, positive=False):
    if (isinstance(value, bool) or not isinstance(value, (int, float))
            or not isfinite(value) or value < 0 or (positive and value == 0)):
        raise ValueError(f"Invalid dimension: {value!r}")
    return float(value)


def xy(value):
    x, y = value
    if any(isinstance(c, bool) or not isinstance(c, (int, float)) or not isfinite(c)
           for c in (x, y)):
        raise ValueError(f"Invalid 2D coordinate: {value!r}")
    return float(x), float(y)


def dot(first, second):
    return first[0] * second[0] + first[1] * second[1]


def polygon(boundary, holes=()):
    shape = Polygon([xy(p) for p in boundary], [[xy(p) for p in ring] for ring in holes])
    if not shape.is_valid or shape.is_empty or shape.area <= 0:
        raise ValueError("Invalid polygon")
    return shape


def line(points):
    result = LineString([xy(p) for p in points])
    if result.is_empty or not result.is_valid or result.length == 0:
        raise ValueError("Invalid centerline")
    return result


@dataclass(frozen=True)
class Copper:
    object_id: str
    kind: str
    layer: str
    base: object
    radius: float = 0.0
    owner: str | None = None
    net: str | None = None

    def clearance(self, other):
        return self.base.distance(other.base) - self.radius - other.radius

    def keepin_clearance(self, keepin):
        if not keepin.covers(self.base):
            return -float("inf")
        return self.base.distance(keepin.boundary) - self.radius


@dataclass(frozen=True)
class Drill:
    object_id: str
    center: tuple
    radius: float
    layers: frozenset


def make_copper(object_id, kind, layer, shape, owner=None, offset=(0, 0), net=None):
    if shape["type"] == "circle":
        base, radius = Point(xy(shape["center"])), number(shape["radius"], positive=True)
    elif shape["type"] == "polygon":
        base, radius = polygon(shape["boundary"], shape.get("holes", ())), 0.0
    elif shape["type"] == "trace":
        base, radius = line(shape["points"]), number(shape["width"], positive=True) / 2
    else:
        raise ValueError(f"{object_id}: unsupported copper {shape['type']}")
    if offset != (0, 0):
        base = translate(base, *offset)
    return Copper(object_id, kind, layer, base, radius, owner, net)


def issue(code, item_id, message, **details):
    return {"item_type": "layout", "item_id": item_id, "reason_code": code,
            "message": message, "related_ids": [], **details}


def failure(board, task, problem):
    baseline = board.get("baseline", {})
    return {
        "status": "failed", "layout_mode": MODE,
        "request_id": task.get("request_id", ""),
        "board_snapshot_id": board.get("board_snapshot_id", ""),
        "coordinate_unit": board.get("coordinate_unit"),
        "drill_points": [], "pin_connections": [], "ground_reservations": [],
        "same_net_short_results": deepcopy(baseline.get("same_net_short_results", [])),
        "object_results": deepcopy(baseline.get("object_results", [])),
        "pin_results": [
            {**pin, "status": "unresolved", "reason_code": problem["reason_code"]}
            if pin["status"] == "planned" else deepcopy(pin)
            for pin in baseline.get("pin_results", [])
        ],
        "unresolved": [problem],
    }


class Placement:
    def __init__(self, board, task):
        self.board, self.task = board, task
        self.baseline, self.layout = board["baseline"], task["four_row_layout"]
        require(self.layout["mode"] == MODE, "INVALID_LAYOUT", "mode", "Unknown layout mode")
        self.preview = self.layout.get("preview_holes_only", False)
        if not isinstance(self.preview, bool):
            raise ValueError("preview_holes_only must be boolean")
        require(self.baseline["status"] == "success" and not self.baseline.get("unresolved"),
                "BASELINE_INCOMPLETE", "baseline", "A complete baseline is required")
        for key in ("board_snapshot_id", "coordinate_unit"):
            require(board[key] and board[key] == self.baseline[key] == task[key],
                    "INVALID_LAYOUT", key, f"{key} differs across inputs")
        require(task["request_id"] and task["request_id"] == self.baseline["request_id"],
                "INVALID_LAYOUT", "request_id", "Request IDs differ")

        self.rules = self.layout["rules"]
        self.step = number(self.layout["displacement_step"], positive=True)
        self.eps = number(self.rules["tolerance"])
        self.hole_gap = number(self.rules["hole_gap"])
        self.origin, self.u, self.v = (xy(self.layout["frame"][key]) for key in ("origin", "u", "v"))
        require(abs(hypot(*self.u) - 1) <= 1e-9 and abs(hypot(*self.v) - 1) <= 1e-9
                and abs(dot(self.u, self.v)) <= 1e-9,
                "INVALID_LAYOUT", "frame", "Expected perpendicular unit vectors")

        points = self.baseline["drill_points"]
        self.points = {point["drill_point_id"]: point for point in points}
        self.necks = {neck["pin_id"]: neck for neck in self.baseline["pin_connections"]}
        require(len(self.points) == len(points) == len({p["pin_id"] for p in points}),
                "INVALID_LAYOUT", "baseline", "Duplicate drill point or Pin ID")
        require(len(self.necks) == len(self.baseline["pin_connections"]),
                "INVALID_LAYOUT", "baseline", "Duplicate Neck Pin ID")
        rows = self.layout["rows"]
        require(tuple(row["role"] for row in rows) == ROLES,
                "INVALID_LAYOUT", "rows", "Expected the four physical rows in low-to-high order")
        self.rows = [tuple(row["drill_point_ids"]) for row in rows]
        ids = [key for row in self.rows for key in row]
        require(all(self.rows) and len(ids) == len(set(ids)) and set(ids) == self.points.keys(),
                "INVALID_LAYOUT", "rows", "Four nonempty rows must partition the baseline holes")
        projections = [[self.local(xy(self.points[key]["position"]))[1] for key in row]
                       for row in self.rows]
        require(all(max(a) + self.eps < min(b) for a, b in pairwise(projections)),
                "INVALID_LAYOUT", "rows", "Physical rows overlap in the transverse direction")
        self.pairs = self.layout["pairs"]
        self.validate_pairs()

        geometry = board["placement_geometry"]
        self.keepins = {layer: polygon(value["boundary"], value.get("holes", ()))
                        for layer, value in geometry["keepins"].items()}
        self.styles, self.pins = geometry["via_styles"], geometry["pins"]
        self.static = [
            make_copper(p["object_id"], p["kind"], p["layer"], p["shape"], net=p["net_id"])
            for p in geometry["fixed_copper"]
        ]
        self.static_drills = [
            Drill(d["object_id"], xy(d["center"]), number(d["radius"], positive=True),
                  frozenset(d["layers"])) for d in geometry["fixed_drills"]
        ]
        self.static += [
            make_copper(key, "pad", layer, shape, owner=key, net=pin["net_id"])
            for key, pin in self.pins.items() for layer, shape in pin["pads"].items()
        ]
        for key in ids:
            point = self.points[key]
            pin_id = point["pin_id"]
            if not self.preview:
                require(pin_id in self.pins and pin_id in self.necks, "GEOMETRY_MISSING", key,
                        "Pin copper and baseline Neck required")
                pin, neck = self.pins[pin_id], self.necks[pin_id]
                require(pin["layer"] == point["layer_from"] == neck["layer"]
                        and pin["layer"] in pin["pads"] and pin["net_id"] == neck["net_id"],
                        "GEOMETRY_MISSING", key, "Inconsistent Pin, Neck, and Via metadata")
            pads, drill = self.via(key, xy(point["position"]))
            require({point["layer_from"], point["layer_to"]} <= drill.layers
                    and {point["layer_from"], point["layer_to"]} <= {pad.layer for pad in pads},
                    "GEOMETRY_MISSING", key, "Padstack does not cover the connection layers")
            for layer in drill.layers | {pad.layer for pad in pads}:
                self.layer_rules(layer)
            if key in self.rows[1] or key in self.rows[2]:
                self.static.extend(pads)
                self.static_drills.append(drill)
                if not self.preview:
                    self.static.append(self.neck(key, self.necks[pin_id]["points"]))

        for short in self.baseline.get("same_net_short_results", []):
            if short.get("status") == "accepted":
                object_id = f"short:{short['first_pin_id']}:{short['second_pin_id']}"
                require(any(c.object_id == object_id for c in self.static),
                        "GEOMETRY_MISSING", object_id, "Accepted short requires its actual copper")

        self.grounds = {ground["side"]: ground for ground in self.layout["ground"]}
        require(set(self.grounds) == {"low", "high"} and len(self.layout["ground"]) == 2,
                "INVALID_LAYOUT", "ground", "Exactly one GND corridor is needed per side")
        require(self.grounds["low"]["corridor_id"] != self.grounds["high"]["corridor_id"],
                "INVALID_LAYOUT", "ground", "GND corridor IDs must be different")
        self.ground_copper = {side: self.ground(item) for side, item in self.grounds.items()}
        for side, row in (("low", self.rows[0]), ("high", self.rows[3])):
            for key in row:
                style = self.styles[self.points[key]["via_type"]]
                require(self.grounds[side]["layer"] in style["pads"], "GEOMETRY_MISSING", key,
                        "Via has no copper on the associated GND layer")
        self.check_ground()
        self.fixed_by_layer = defaultdict(list)
        for item in self.static:
            self.fixed_by_layer[item.layer].append(item)

    def local(self, point):
        delta = point[0] - self.origin[0], point[1] - self.origin[1]
        return dot(delta, self.u), dot(delta, self.v)

    def layer_rules(self, layer):
        require(layer in self.keepins and layer in self.rules["clearance_by_layer"],
                "GEOMETRY_MISSING", layer, "Layer Keepin and explicit clearance rules required")
        rules = self.rules["clearance_by_layer"][layer]
        for key in ("via_via", "via_pad", "via_trace", "trace_pad", "trace_trace",
                    "via_keepin", "trace_keepin"):
            number(rules[key])
        return rules

    def validate_pairs(self):
        seen, pair_ids = set(), set()
        for pair in self.pairs:
            member = pair["drill_point_ids"]
            key = pair["pair_id"]
            require(len(member) == len(set(member)) == 2 and key not in pair_ids
                    and not seen.intersection(member)
                    and any(set(member) <= set(row) for row in (self.rows[0], self.rows[3])),
                    "INVALID_LAYOUT", key, "Each pair must have two unique holes in one outer row")
            pair_ids.add(key)
            seen.update(member)
            for rule in ("min_via_center_distance", "max_via_center_distance", "max_neck_length_delta"):
                if rule in pair:
                    number(pair[rule])
            require(not self.preview or "max_neck_length_delta" not in pair,
                    "INVALID_LAYOUT", key, "A hole-only preview cannot check Neck lengths")
        require(all(seen.intersection(row) for row in (self.rows[0], self.rows[3])),
                "INVALID_LAYOUT", "pairs", "Each outer row requires at least one pair")

    def via(self, key, center):
        point = self.points[key]
        style = self.styles[point["via_type"]]
        pads = [make_copper(key, "via", layer, shape, point["pin_id"], center,
                            self.pins[point["pin_id"]]["net_id"] if not self.preview else None)
                for layer, shape in style["pads"].items()]
        return pads, Drill(key, center, number(style["drill_radius"], positive=True),
                           frozenset(style["drill_layers"]))

    def neck(self, key, points):
        pin_id = self.points[key]["pin_id"]
        original = self.necks[pin_id]
        return make_copper(f"neck:{pin_id}", "trace", original["layer"],
                           {"type": "trace", "points": points, "width": original["width"]},
                           pin_id, net=original["net_id"])

    def ground(self, item):
        key = item["corridor_id"]
        line_projection = [self.local(xy(point))[0] for point in item["centerline"]]
        require(len(line_projection) >= 2 and all(b > a for a, b in pairwise(line_projection)),
                "GROUND_CORRIDOR_INVALID", key, "GND centerline must advance along the row")
        self.layer_rules(item["layer"])
        number(item["keepin_gap"])
        number(item["signal_gap"])
        require(bool(item["net_id"]), "GROUND_CORRIDOR_INVALID", key, "A GND net is required")
        return make_copper(key, "trace", item["layer"],
                           {"type": "trace", "points": item["centerline"], "width": item["width"]},
                           net=item["net_id"])

    def conflicts(self, a, b, minimum):
        clearance = a.clearance(b)
        return clearance < minimum - self.eps or (
            a.radius == b.radius == 0 and a.base.relate_pattern(b.base, "T********"))

    def rule(self, a, b):
        key = "_".join(sorted((a.kind, b.kind), key=("via", "trace", "pad").index))
        default = number(self.rules["clearance_by_layer"][a.layer][key])
        by_net = self.rules.get("net_clearance_by_layer", {}).get(a.layer, {})
        return max(number(by_net.get(net, {}).get(key, default)) for net in (a.net, b.net))

    def check_ground(self):
        for side, ground in self.ground_copper.items():
            item = self.grounds[side]
            kind = item["kind"]
            require(kind in ("existing", "reserved"), "GROUND_CORRIDOR_INVALID", ground.object_id,
                    "Unknown ground corridor kind")
            if kind == "existing":
                source_id = item["object_id"]
                raw = next((c for c in self.board["placement_geometry"]["fixed_copper"]
                            if c["object_id"] == source_id and c["layer"] == ground.layer), None)
                represented = next((c for c in self.static if c.object_id == source_id
                                    and c.layer == ground.layer), None)
                require(raw and raw["net_id"] == item["net_id"] and represented
                        and ground.base.equals(represented.base)
                        and abs(ground.radius - represented.radius) <= self.eps,
                        "GROUND_CORRIDOR_INVALID", ground.object_id,
                        "Existing ground does not match fixed copper or net")
                self.static.remove(represented)
            keepin_rule = max(item["keepin_gap"], self.layer_rules(ground.layer)["trace_keepin"])
            require(ground.keepin_clearance(self.keepins[ground.layer]) >= keepin_rule - self.eps,
                    "GROUND_CORRIDOR_INVALID", ground.object_id, "GND copper violates Keepin clearance")
            for obstacle in self.static:
                if obstacle.layer != ground.layer:
                    continue
                require(not self.conflicts(ground, obstacle,
                                           max(item["signal_gap"], self.rule(ground, obstacle))),
                        "GROUND_CORRIDOR_INVALID", ground.object_id,
                        f"GND conflicts with {obstacle.object_id}")
        low, high = self.ground_copper["low"], self.ground_copper["high"]
        if low.layer == high.layer:
            required = max(self.rule(low, high), *(g["signal_gap"] for g in self.grounds.values()))
            require(not self.conflicts(low, high, required), "GROUND_CORRIDOR_INVALID",
                    low.object_id, f"GND conflicts with {high.object_id}")

    def copper_issue(self, item, peers=()):
        minimum = self.rules["clearance_by_layer"][item.layer][item.kind + "_keepin"]
        measured = item.keepin_clearance(self.keepins[item.layer])
        if measured < minimum - self.eps:
            return self.limit(item, f"keepin:{item.layer}", minimum, measured)
        for side, ground in self.ground_copper.items():
            if ground.layer == item.layer:
                minimum = max(self.grounds[side]["signal_gap"], self.rule(ground, item))
                if self.conflicts(item, ground, minimum):
                    return self.limit(item, ground.object_id, minimum, item.clearance(ground))
        return self.peer_issue(item, (*self.fixed_by_layer[item.layer], *peers))

    def peer_issue(self, item, peers):
        for peer in peers:
            if peer.layer != item.layer or (peer.owner == item.owner
                    and {item.kind, peer.kind} in ({"via", "trace"}, {"pad", "trace"})):
                continue
            minimum = self.rule(item, peer)
            if self.conflicts(item, peer, minimum):
                return self.limit(item, peer.object_id, minimum, item.clearance(peer))
        return None

    @staticmethod
    def limit(item, other, required, measured):
        return {"item_id": item.object_id, "object_id": other, "layer": item.layer,
                "required": required, "measured": measured if isfinite(measured) else None}

    def drill_issue(self, drill, peers):
        for other in peers:
            if drill.layers.isdisjoint(other.layers):
                continue
            measured = hypot(drill.center[0] - other.center[0], drill.center[1] - other.center[1])
            measured -= drill.radius + other.radius
            if measured < self.hole_gap - self.eps:
                return {"item_id": drill.object_id, "object_id": other.object_id,
                        "rule": "hole_gap", "required": self.hole_gap, "measured": measured}
        return None

    def ground_order(self, pad, side):
        # The local pad projection must fit the centerline length. The capsule
        # distance check separately guards the full copper shapes at every point.
        ground = self.grounds[side]
        coords = (pad.base.exterior.coords if pad.base.geom_type == "Polygon" else pad.base.coords)
        us = [self.local(xy(p))[0] for p in coords]
        nodes = [self.local(xy(p)) for p in ground["centerline"]]
        lo, hi = min(us) - pad.radius, max(us) + pad.radius
        if lo < nodes[0][0] - self.eps or hi > nodes[-1][0] + self.eps:
            return False
        pos = self.local(xy(pad.base.centroid.coords[0]))
        for (u0, v0), (u1, v1) in pairwise(nodes):
            if u0 - self.eps <= pos[0] <= u1 + self.eps:
                edge_v = v0 + (v1 - v0) * (pos[0] - u0) / (u1 - u0)
                return pos[1] > edge_v if side == "low" else pos[1] < edge_v
        return False

    def neck_options(self, key, center, pads, all_pads):
        pin_id = self.points[key]["pin_id"]
        start = xy(self.pins[pin_id]["position"])
        delta = center[0] - start[0], center[1] - start[1]
        across_u, across_v = dot(delta, self.u), dot(delta, self.v)
        paths = [(start, center)]
        if abs(across_u) > self.eps and abs(across_v) > self.eps:
            paths.extend((start, (start[0] + unit[0] * d, start[1] + unit[1] * d), center)
                         for unit, d in ((self.u, across_u), (self.v, across_v)))
        for path in paths:
            if path[0] == path[-1]:
                continue
            trace = self.neck(key, path)
            if not any(pin.owner == pin_id and pin.kind == "pad"
                       and pin.layer == trace.layer and pin.clearance(trace) <= self.eps
                       for pin in self.fixed_by_layer[trace.layer]):
                continue
            if not any(pad.layer == trace.layer and pad.clearance(trace) <= self.eps for pad in pads):
                continue
            blocked = self.copper_issue(trace, all_pads)
            if blocked is None:
                yield path, trace

    def upper_bound(self, side, row):
        sign = -1 if side == "low" else 1
        ground = self.ground_copper[side]
        ground_v = [sign * self.local(xy(p))[1] for p in ground.base.coords]
        outermost = max(ground_v)
        parallel = outermost - min(ground_v) <= self.eps
        # Project physical distances into local v even for rounded frame axes.
        normal_projection = abs(self.u[0] * self.v[1] - self.u[1] * self.v[0]) / hypot(*self.u)
        shift_projection = dot(self.v, self.v)
        keepin_limits = {}
        bounds = []
        for key in row:
            point = self.points[key]
            position = xy(point["position"])
            for pad in self.via(key, position)[0]:
                if pad.layer not in keepin_limits:
                    coordinates = self.keepins[pad.layer].exterior.coords
                    keepin_limits[pad.layer] = max(sign * self.local(xy(p))[1] for p in coordinates)
                bounds.append(keepin_limits[pad.layer] - sign * self.local(position)[1] + self.eps)
                if pad.layer == ground.layer:
                    center_v = self.local(xy(pad.base.centroid.coords[0]))[1]
                    room = outermost - sign * center_v
                    if parallel and pad.base.geom_type == "Point" and pad.radius > self.eps:
                        # A covered circular land needs this center-to-centerline
                        # distance even before checking the other copper and Necks.
                        gap = max(self.grounds[side]["signal_gap"], self.rule(ground, pad))
                        needed = ground.radius + gap + pad.radius - self.eps
                        bounds.append((room - needed * normal_projection) / shift_projection)
                    else:
                        bounds.append(room + self.eps)
        return floor(min(bounds) / self.step)

    def pair_issue(self, positions, paths):
        for pair in self.pairs:
            a, b = pair["drill_point_ids"]
            if a not in positions:
                continue
            distance = Point(positions[a]).distance(Point(positions[b]))
            for field, measured, sign in (("min_via_center_distance", distance, 1),
                                          ("max_via_center_distance", distance, -1)):
                if field in pair and sign * (measured - pair[field]) < -self.eps:
                    return {"item_id": pair["pair_id"], "rule": field,
                            "required": pair[field], "measured": measured}
            if paths is not None and "max_neck_length_delta" in pair:
                difference = abs(line(paths[a]).length - line(paths[b]).length)
                if difference > pair["max_neck_length_delta"] + self.eps:
                    return {"item_id": pair["pair_id"], "rule": "max_neck_length_delta",
                            "required": pair["max_neck_length_delta"], "measured": difference}
        return None

    def row_at(self, side, steps):
        row, sign = (self.rows[0], -1) if side == "low" else (self.rows[3], 1)
        shift = steps * self.step * sign
        pads, drills, positions, via_pads = [], [], {}, {}
        for key in row:
            x, y = xy(self.points[key]["position"])
            center = x + shift * self.v[0], y + shift * self.v[1]
            positions[key] = center
            new_pads, drill = self.via(key, center)
            via_pads[key] = new_pads
            for pad in new_pads:
                if pad.layer == self.grounds[side]["layer"] and not self.ground_order(pad, side):
                    return None, {"item_id": key, "object_id": self.grounds[side]["corridor_id"],
                                  "layer": pad.layer, "rule": "ground_corridor_side_or_coverage"}
                blocked = self.copper_issue(pad, pads)
                if blocked:
                    return None, blocked
            blocked = self.drill_issue(drill, (*self.static_drills, *drills))
            if blocked:
                return None, blocked
            pads.extend(new_pads)
            drills.append(drill)
        blocked = self.pair_issue(positions, None)
        if blocked:
            return None, blocked
        options = {}
        if not self.preview:
            for key in row:
                options[key] = tuple(self.neck_options(key, positions[key], via_pads[key], pads))
                if not options[key]:
                    return None, {"item_id": key, "rule": "neck_templates_exhausted"}
        return (positions, pads, drills, options), None

    def compatible_paths(self, row_options, all_pads, positions):
        items = list(row_options.items())
        paths, traces = {}, []

        def visit(index):
            if index == len(items):
                if self.pair_issue(positions, paths) is None:
                    return dict(paths)
                return None
            key, options = items[index]
            for path, trace in options:
                if self.peer_issue(trace, (*all_pads, *traces)):
                    continue
                paths[key] = path
                traces.append(trace)
                result = visit(index + 1)
                if result is not None:
                    return result
                del paths[key]
                traces.pop()
            return None

        return visit(0)

    def combine(self, low, high):
        low_pos, low_pads, low_drills, low_paths = low
        high_pos, high_pads, high_drills, high_paths = high
        for item in high_pads:
            blocked = self.peer_issue(item, low_pads)
            if blocked:
                return None, blocked
        for item in high_drills:
            blocked = self.drill_issue(item, low_drills)
            if blocked:
                return None, blocked
        positions = {**low_pos, **high_pos}
        if self.preview:
            return (positions, {}), None
        paths = self.compatible_paths({**low_paths, **high_paths}, low_pads + high_pads, positions)
        if paths is None:
            return None, {"item_id": "both_rows", "rule": "joint_neck_templates_exhausted"}
        return (positions, paths), None

    def solve(self):
        cache = {"low": {}, "high": {}}
        bounds = {side: self.upper_bound(side, row)
                  for side, row in (("low", self.rows[0]), ("high", self.rows[3]))}

        def candidate(side, steps):
            if steps not in cache[side]:
                cache[side][steps] = self.row_at(side, steps)
            return cache[side][steps]

        def next_valid(side, steps):
            for k in range(steps, -1, -1):
                if candidate(side, k)[0] is not None:
                    return k
            return None

        low, high = (next_valid(side, bounds[side]) for side in ("low", "high"))
        for side, count in (("low", low), ("high", high)):
            if count is None:
                return failure(self.board, self.task, issue(
                    "OUTER_ROW_NO_SOLUTION", side, "No legal displacement for this row",
                    limiting_check=candidate(side, 0)[1],
                ))
        queue, visited = [], set()

        def enqueue(a, b):
            if a is not None and b is not None and (a, b) not in visited:
                visited.add((a, b))
                heappush(queue, (-a - b, -a, -b))

        enqueue(low, high)
        while queue:
            _, a, b = heappop(queue)
            a, b = -a, -b
            selected, blocked = self.combine(candidate("low", a)[0], candidate("high", b)[0])
            if selected is not None:
                checks = {}
                for side, count, other_side, other_count in (("low", a, "high", b),
                                                            ("high", b, "low", a)):
                    row, individual_issue = candidate(side, count + 1)
                    if individual_issue is None:
                        other = candidate(other_side, other_count)[0]
                        _, individual_issue = self.combine(*( (row, other) if side == "low" else (other, row)))
                    checks[side] = individual_issue
                return self.result(selected, {"low": a, "high": b}, checks)
            enqueue(next_valid("low", a - 1), b)
            enqueue(a, next_valid("high", b - 1))
        return failure(self.board, self.task, issue(
            "OUTER_ROW_NO_SOLUTION", "both_rows", "No jointly legal pair of row displacements",
            limiting_check=blocked,
        ))

    def result(self, selected, steps, checks):
        positions, paths = selected
        result = deepcopy(self.baseline)
        result.update(layout_mode=MODE, preview_holes_only=self.preview)
        by_pin = {}
        for point in result["drill_points"]:
            key = point["drill_point_id"]
            if key in positions:
                center = positions[key]
                point["position"] = list(center)
                if not self.preview:
                    pin_y = self.pins[point["pin_id"]]["position"][1]
                    point["side"] = "up" if center[1] > pin_y else "down" if center[1] < pin_y else "side"
                    by_pin[point["pin_id"]] = paths[key]
        for neck in result["pin_connections"]:
            if neck["pin_id"] in by_pin:
                neck["points"] = [list(p) for p in by_pin[neck["pin_id"]]]
        result["ground_reservations"] = [
            {key: deepcopy(g[key]) for key in (
                "corridor_id", "net_id", "layer", "centerline", "width", "signal_gap")}
            for g in self.grounds.values() if g["kind"] == "reserved"
        ]
        result["layout_report"] = {}
        for side, row in (("low", self.rows[0]), ("high", self.rows[3])):
            ground = self.ground_copper[side]
            pads = [pad for key in row for pad in self.via(key, positions[key])[0]
                    if pad.layer == ground.layer]
            result["layout_report"][side] = {
                "displacement_steps": steps[side], "displacement": steps[side] * self.step,
                "before": {key: self.points[key]["position"] for key in row},
                "after": {key: list(positions[key]) for key in row},
                "keepin_to_ground_copper": ground.keepin_clearance(self.keepins[ground.layer]),
                "ground_to_via_copper": min((ground.clearance(pad) for pad in pads), default=None),
                "next_step_blocked_by": checks[side],
            }
        return result


def plan_outer_rows(board, task):
    """Return a plan from the two JSON objects. No board files are modified."""
    try:
        return Placement(board, task).solve()
    except InvalidPlan as exc:
        return failure(board, task, issue(exc.code, exc.item_id, str(exc)))
    except (KeyError, TypeError, ValueError) as exc:
        return failure(board, task, issue("INVALID_INPUT", "request", str(exc)))


def build_routing_handoff(plan):
    ready = (plan["status"] == "success" and not plan.get("unresolved")
             and not plan.get("preview_holes_only"))
    fields = {"vias": "drill_points", "necks": "pin_connections",
              "direct_connections": "same_net_short_results",
              "ground_reservations": "ground_reservations"}
    overlay = {target: deepcopy(plan.get(source, [])) if ready else []
               for target, source in fields.items()}
    overlay["direct_connections"] = [
        row for row in overlay["direct_connections"] if row["status"] == "accepted"]
    return {
        "schema_version": "pcb_pre_drill_route_handoff_v2", "board_effect": "not_applied",
        "status": "ready" if ready else "blocked", "request_id": plan["request_id"],
        "board_snapshot_id": plan["board_snapshot_id"], "coordinate_unit": plan["coordinate_unit"],
        "planned_overlay": overlay, "unresolved": deepcopy(plan.get("unresolved", [])),
        **({"reason_code": "HOLE_PREVIEW_ONLY"} if plan.get("preview_holes_only") else {}),
    }
