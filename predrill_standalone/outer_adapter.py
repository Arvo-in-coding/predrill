"""Adapt the original predrill export and result to the independent row solver."""
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from shapely.geometry import LineString

sys.path.insert(0, str(Path(__file__).resolve().parent / "legacy"))
from board_geometry import from_geometry
from board_model import build
from predrill import pin_rows, plan_vias
from outer_rows import MODE, ROLES, build_routing_handoff, plan_outer_rows


CM_RULE = {
    "via_via": "THRUVIA_TO_THRUVIA_SPACING",
    "via_pad": "SMDPIN_TO_THRUVIA_SPACING",
    "via_trace": "LINE_TO_THRUVIA_SPACING",
    "trace_pad": "LINE_TO_SMDPIN_SPACING",
    "trace_trace": "LINE_TO_LINE_SPACING",
}


def polygon_record(shape):
    if shape.geom_type != "Polygon":
        raise ValueError(f"Expected one polygon, got {shape.geom_type}")
    return {"boundary": [list(p) for p in shape.exterior.coords],
            "holes": [[list(p) for p in ring.coords] for ring in shape.interiors]}


def choose_ground(boundary, origin, u, v, side, points, width, keepin_gap, pad_radius, grid):
    # A straight corridor covers the complete row. Find a conservative
    # transverse ordinate in the eroded real Keepin, then verify its full line.
    along = (points - origin) @ u
    across = (points - origin) @ v
    a, b = float(along.min() - pad_radius - 2 * grid), float(along.max() + pad_radius + 2 * grid)
    inner = boundary.buffer(-(width / 2 + keepin_gap + grid))
    search = np.hypot(boundary.bounds[2] - boundary.bounds[0],
                      boundary.bounds[3] - boundary.bounds[1])
    sign = -1 if side == "low" else 1
    edges = []
    for x in np.linspace(a, b, 17):
        base = origin + u * x
        cut = inner.intersection(LineString([base - v * search, base + v * search]))
        parts = [cut] if cut.geom_type == "LineString" else getattr(cut, "geoms", [])
        for part in parts:
            if part.geom_type != "LineString" or part.is_empty:
                continue
            projected = (np.asarray(part.coords) - origin) @ v
            if projected.min() <= across.mean() <= projected.max():
                edges.append(float(max(sign * projected)))
                break
        else:
            raise ValueError(f"{side}: the Keepin has no common region around the outer row")
    last = float(max(sign * across))
    edge = min(edges)
    while edge > last:
        endpoints = [list(origin + u * x + v * (sign * edge)) for x in (a, b)]
        centerline = LineString(endpoints)
        if boundary.covers(centerline) and boundary.boundary.distance(centerline) >= width / 2 + keepin_gap:
            return endpoints
        edge -= grid
    raise ValueError(f"{side}: no straight GND reservation fits the exported Keepin")


def adapt(geometry, constraints, original, refdes, *, step=0.005, keepin_gap=0.04,
          ground_net="GND", pair_pin_ids=None, native=None):
    if original["status"] != "proposed_geometry" or original["blocked_rows"]:
        raise ValueError("The original plan must be complete")
    if not np.isfinite(step) or step <= 0 or not np.isfinite(keepin_gap) or keepin_gap < 0:
        raise ValueError("Step must be positive and Keepin gap must be nonnegative")
    if native is None:
        native, _ = from_geometry(geometry)
    current = build({"pcb_geometry.json": geometry, "native_copper.json": native,
                     "pcb_constraints_p85.json": constraints}, geometry_tolerance_dbu=.05)
    physical_rows, _ = pin_rows(geometry, [refdes])
    if len(physical_rows) != 4:
        raise ValueError(f"{refdes} requires exactly four populated physical rows")
    original_rows = {row["row_id"]: row for row in original["rows"] if row["group_id"] == refdes}
    original_vias = {via["id"]: via for via in original["vias"]}
    original_necks = {neck["from_target_id"]: neck for neck in original["local_segments"]}
    if len(original_rows) != 4 or set(original_rows) != {row["row_id"] for row in physical_rows}:
        raise ValueError(f"Expected four complete baseline rows for {refdes}")
    u = np.array(physical_rows[0]["tangent"])
    v = np.array([-u[1], u[0]])
    if v @ physical_rows[-1]["outward"] < 0:
        v *= -1
    origin = np.asarray(physical_rows[0]["points"][0])
    by_row = {}
    for via in original["vias"]:
        if via["group_id"] == refdes:
            by_row.setdefault(via["row_id"], []).append(via["id"])
    row_names = sorted(by_row, key=lambda row_id: np.mean([
        (np.array(original_vias[key]["xy_mm"]) - origin) @ v for key in by_row[row_id]]))
    rows = [{"role": role, "drill_point_ids": by_row[row_id]}
            for role, row_id in zip(ROLES, row_names, strict=True)]
    found_layers = {original_rows[row_id]["connection_layer"] for row_id in row_names}
    if len(found_layers) != 1:
        raise ValueError("A single connection layer is required for this adapter")
    layer = found_layers.pop()
    target_layer = next(name for name in ("TOP", "BOTTOM", *current["layers"])
                        if name != layer and name in current["layers"])
    selected = {key for row in rows for key in row["drill_point_ids"]}
    if pair_pin_ids is None:
        # The export omits differential-pair membership. Group adjacent holes for the demo.
        pair_pin_ids = []
        for row in (rows[0], rows[-1]):
            members = [original_vias[key]["target_id"] for key in row["drill_point_ids"]]
            pair_pin_ids.extend(zip(members[::2], members[1::2]))
    layout_pairs = [{"pair_id": f"pair:{i}", "drill_point_ids": ["via:" + p for p in pair]}
                    for i, pair in enumerate(pair_pin_ids, 1)]

    pins = {}
    fixed = []
    fixed_drills = []
    for obstacle in current["obstacles"]:
        oid, kind, lyr = obstacle["id"], obstacle["kind"], obstacle["layer"]
        shape = {"type": "polygon", **polygon_record(obstacle["geometry"])}
        if kind == "pin":
            pin = pins.setdefault(oid, {"net_id": obstacle["net"], "pads": {}})
            pin["pads"][lyr] = shape
            if lyr == layer or "layer" not in pin:
                pin.update(layer=lyr, position=current["pins"][oid]["anchors"][lyr])
        elif kind == "path":
            fixed.append({"object_id": oid, "kind": "trace", "net_id": obstacle["net"],
                          "layer": lyr, "shape": shape})
        else:
            raise ValueError(f"{oid}: {kind} requires explicit adapter geometry and rules")
    padstack = original["padstack"]
    radius = padstack["land_diameter_mm"] / 2
    drill_radius = padstack["drill_diameter_mm"] / 2
    pad_shape = {"type": "circle", "center": [0.0, 0.0], "radius": radius}
    stack = next(s for s in geometry["padstacks"] if s["name"] == padstack["name"])
    pad_layers = [pad["layer"].split("/")[-1] for pad in stack["pads"]
                  if pad["type"] == "REGULAR" and pad["layer"].startswith("ETCH/")]
    for via in original["vias"]:
        if via["id"] in selected:
            continue
        neck = original_necks[via["target_id"]]
        fixed_drills.append({"object_id": via["id"], "center": via["xy_mm"], "radius": drill_radius,
                             "layers": current["layers"]})
        fixed.extend({"object_id": via["id"], "kind": "via", "net_id": via["net"], "layer": lyr,
                      "shape": {**pad_shape, "center": via["xy_mm"]}} for lyr in pad_layers)
        fixed.append({"object_id": neck["id"], "kind": "trace", "net_id": neck["net"],
                      "layer": neck["layer"].split("/")[-1], "shape": {
                          "type": "trace", "points": neck["points_mm"], "width": neck["width_mm"]}})
    nets = {o["net_id"] for o in fixed if o["net_id"]} | {
        pin["net_id"] for pin in pins.values() if pin["net_id"]} | {ground_net}
    cm = current["rules"]
    grid = 1 / current["scale"]
    defaults = {lyr: {key: cm.value(None, rule, lyr) for key, rule in CM_RULE.items()}
                | {"via_keepin": grid, "trace_keepin": grid} for lyr in current["layers"]}
    net_rules = {lyr: {net: {key: cm.value(net, rule, lyr) for key, rule in CM_RULE.items()}
                       for net in sorted(nets)} for lyr in current["layers"]}
    hole_gap = max(cm.value(net, "HOLE_TO_HOLE_SPACING", lyr)
                   for net in nets for lyr in current["layers"])
    ground_width = cm.width(ground_net, layer)
    grounds = []
    for side, row in (("low", rows[0]), ("high", rows[-1])):
        positions = np.asarray([original_vias[key]["xy_mm"] for key in row["drill_point_ids"]])
        grounds.append({
            "side": side, "corridor_id": f"{refdes}:GND:{side}", "kind": "reserved",
            "net_id": ground_net, "layer": layer, "width": ground_width, "keepin_gap": keepin_gap,
            "signal_gap": cm.value(ground_net, CM_RULE["via_trace"], layer),
            "centerline": choose_ground(current["boundaries"][layer], origin, u, v, side,
                                        positions, ground_width, keepin_gap, radius, grid),
        })
    snapshot_id = hashlib.sha256(json.dumps(geometry, sort_keys=True).encode()).hexdigest()
    provenance = {"request_id": f"{refdes}-outer", "board_snapshot_id": snapshot_id,
                  "coordinate_unit": "mm"}
    normalized_vias, normalized_necks = [], []
    for via in original["vias"]:
        if via["id"] not in selected:
            continue
        raw = original_necks[via["target_id"]]
        normalized_vias.append({
            "drill_point_id": via["id"], "pin_id": via["target_id"], "position": via["xy_mm"],
            "via_type": via["padstack_name"], "row_id": via["row_id"], "layer_from": layer,
            "layer_to": target_layer, "coordinate_unit": "mm",
        })
        normalized_necks.append({"pin_id": via["target_id"], "points": raw["points_mm"],
                                 "width": raw["width_mm"], "layer": layer, "net_id": raw["net_id"]})
    board = {**provenance, "baseline": {
        **provenance, "status": "success", "drill_points": normalized_vias,
        "pin_connections": normalized_necks, "unresolved": [],
        "pin_results": [{"pin_id": p["pin_id"], "status": "planned"} for p in normalized_vias],
    }, "placement_geometry": {
        "pins": pins, "keepins": {k: polygon_record(v) for k, v in current["boundaries"].items()},
        "via_styles": {padstack["name"]: {
            "drill_radius": drill_radius, "drill_layers": current["layers"],
            "pads": {lyr: pad_shape for lyr in pad_layers},
        }}, "fixed_copper": fixed, "fixed_drills": fixed_drills,
    }}
    task = {**provenance, "four_row_layout": {
        "mode": MODE, "frame": {"origin": origin.tolist(), "u": u.tolist(), "v": v.tolist()},
        "rows": rows, "pairs": layout_pairs, "displacement_step": step, "ground": grounds,
        "rules": {"clearance_by_layer": defaults, "net_clearance_by_layer": net_rules,
                  "hole_gap": hole_gap, "tolerance": 1e-8},
    }}
    return board, task


def apply_outer(geometry, constraints, original, refdes, **options):
    board, task = adapt(geometry, constraints, original, refdes, **options)
    plan = plan_outer_rows(board, task)
    result = deepcopy(original)
    handoff = build_routing_handoff(plan)
    if handoff["status"] != "ready":
        result.update(status="blocked", vias=[], local_segments=[], outer_layout=plan,
                      routing_handoff=handoff)
        return result
    positions = {key: xy for side in plan["layout_report"].values() for key, xy in side["after"].items()}
    paths = {new["pin_id"]: new["points"] for new in plan["pin_connections"]}
    for via in result["vias"]:
        if via["id"] in positions:
            via["xy_mm"] = via["escape_entry"]["xy_mm"] = positions[via["id"]]
    for neck in result["local_segments"]:
        if neck["to_via_id"] in positions:
            neck["points_mm"] = paths[neck["from_target_id"]]
    result.update(outer_layout=plan, routing_handoff=handoff)
    for row in result["rows"]:
        if row["group_id"] == refdes and row["pin_ids"]:
            first = "via:" + row["pin_ids"][0]
            for side, data in plan["layout_report"].items():
                if first in data["after"]:
                    row.update(outer_layout_side=side, outer_layout_displacement_mm=data["displacement"])
    return result


def plans_from_exports(geometry, constraints, refdes, **options):
    copper, approximations = from_geometry(geometry)
    connectors = [s["refdes"] for s in geometry["symbols"] if s["refdes"].upper().startswith("J")]
    original = plan_vias(geometry, copper, constraints, components=connectors)
    original["input_policy"]["decision_files"] = ["pcb_geometry.json", "pcb_constraints_p85.json"]
    original["input_policy"]["copper_source"] = "derived_from_pcb_geometry"
    original["geometry_approximations"] = approximations
    expanded = apply_outer(geometry, constraints, original, refdes, native=copper, **options)
    return original, expanded


def plan_from_exports(geometry, constraints, refdes, **options):
    return plans_from_exports(geometry, constraints, refdes, **options)[1]
