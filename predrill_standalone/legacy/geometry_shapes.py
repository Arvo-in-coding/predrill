"""Normalized PCB geometry extraction for the target router.

All internal coordinates are kept in source DBU.  Curves are discretized with
an explicit sagitta tolerance; callers must retain that tolerance in outputs.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass, field
from typing import Any, Iterable

from shapely import make_valid
from shapely.affinity import rotate
from shapely.geometry import GeometryCollection, LineString, Point, Polygon, box
from shapely.ops import unary_union


class GeometryInputError(ValueError):
    """Raised when source geometry cannot be interpreted safely."""


def canonical_layer(raw: Any, etch_layers: Iterable[str]) -> str | None:
    if raw is None:
        return None
    text = str(raw).strip()
    if not text:
        return None
    upper = text.upper()
    etch = {str(layer).upper(): str(layer) for layer in etch_layers}
    if upper in {"ALL", "ROUTE KEEPIN/ALL", "ROUTE KEEPOUT/ALL"}:
        return "ALL"
    tail = text.rsplit("/", 1)[-1].strip()
    return etch.get(tail.upper())


def etch_layers_from_geometry(data: dict[str, Any]) -> list[str]:
    layers: list[str] = []
    for group in data.get("layer_groups") or []:
        if str(group.get("name", "")).upper() != "ETCH":
            continue
        for item in group.get("group_member") or []:
            if item.get("obj_type") == "layer" and item.get("is_etch"):
                name = item.get("name")
                if name and name not in layers:
                    layers.append(str(name))
    if not layers:
        raise GeometryInputError("Geometry export does not declare an ETCH layer group")
    return layers


def _xy(value: Any, label: str) -> tuple[float, float]:
    if not isinstance(value, (list, tuple)) or len(value) < 2:
        raise GeometryInputError(f"{label} must contain an [x,y] coordinate")
    x, y = float(value[0]), float(value[1])
    if not math.isfinite(x) or not math.isfinite(y):
        raise GeometryInputError(f"{label} has a non-finite coordinate")
    return x, y


def _arc_points(segment: dict[str, Any], tolerance_dbu: float) -> list[tuple[float, float]]:
    start, end = (_xy(p, "arc endpoint") for p in segment.get("start_end", []))
    center = _xy(segment.get("center"), "arc center")
    radius = float(segment.get("radius") or math.dist(start, center))
    if radius <= 0 or not math.isfinite(radius):
        raise GeometryInputError("Arc has an invalid radius")
    a0 = math.atan2(start[1] - center[1], start[0] - center[0])
    a1 = math.atan2(end[1] - center[1], end[0] - center[0])
    clockwise = bool(segment.get("is_clockwise", False))
    if clockwise:
        sweep = -((a0 - a1) % (2 * math.pi))
    else:
        sweep = (a1 - a0) % (2 * math.pi)
    if abs(sweep) < 1e-12:
        if segment.get("is_circle"):
            sweep = -2 * math.pi if clockwise else 2 * math.pi
        else:
            return [start, end]
    tolerance = max(0.25, float(tolerance_dbu))
    ratio = min(1.0, tolerance / radius)
    max_angle = 2.0 * math.acos(max(-1.0, 1.0 - ratio))
    max_angle = max(1e-4, min(max_angle, math.pi / 8))
    count = max(1, math.ceil(abs(sweep) / max_angle))
    points = [
        (center[0] + radius * math.cos(a0 + sweep * i / count),
         center[1] + radius * math.sin(a0 + sweep * i / count))
        for i in range(count + 1)
    ]
    points[0], points[-1] = start, end
    return points


def path_points(segments: list[dict[str, Any]], tolerance_dbu: float) -> list[tuple[float, float]]:
    if not segments:
        raise GeometryInputError("A contour has no segments")
    points: list[tuple[float, float]] = []
    for segment in segments:
        kind = str(segment.get("obj_type", "")).lower()
        if kind == "line":
            ends = segment.get("start_end") or []
            if len(ends) != 2:
                raise GeometryInputError("A line segment has no start/end pair")
            fragment = [_xy(ends[0], "line start"), _xy(ends[1], "line end")]
        elif kind == "arc":
            fragment = _arc_points(segment, tolerance_dbu)
        else:
            raise GeometryInputError(f"Unsupported contour segment type: {kind or 'missing'}")
        if points and math.dist(points[-1], fragment[0]) > max(2.0, tolerance_dbu):
            raise GeometryInputError("Contour segments are not connected in source order")
        points.extend(fragment[1:] if points else fragment)
    if len(points) < 3:
        raise GeometryInputError("A contour has fewer than three points")
    if math.dist(points[0], points[-1]) > max(2.0, tolerance_dbu):
        raise GeometryInputError("A contour is not closed")
    points[-1] = points[0]
    return points


def _shape_from_record(record: dict[str, Any], tolerance_dbu: float):
    segments = record.get("segments") or []
    if segments:
        points = path_points(segments, tolerance_dbu)
    else:
        vertices = record.get("vertices") or []
        points = [_xy(v[0] if isinstance(v, (tuple, list)) and len(v) == 2 and isinstance(v[0], (list, tuple)) else v, "shape vertex") for v in vertices]
        if len(points) < 3:
            raise GeometryInputError("Shape has neither usable segments nor vertices")
        if points[0] != points[-1]:
            points.append(points[0])
    polygon = make_valid(Polygon(points))
    if polygon.is_empty:
        raise GeometryInputError("Shape polygon is empty after validity repair")
    holes = []
    for void in record.get("voids") or []:
        void_shape = _shape_from_record(void, tolerance_dbu)
        holes.append(void_shape)
    if holes:
        polygon = polygon.difference(unary_union(holes))
    return make_valid(polygon)


def _layer_set(record: dict[str, Any], etch_layers: list[str]) -> set[str]:
    raw = record.get("layer")
    layer = canonical_layer(raw, etch_layers)
    if layer == "ALL":
        return set(etch_layers)
    return {layer} if layer else set()


def _pad_shape(pin: dict[str, Any], pad: dict[str, Any], tolerance_dbu: float = 10.0) -> tuple[Any, str]:
    """Create a pad polygon from its exported contour or a conservative bbox."""
    center = _xy(pin.get("xy"), "pin center")
    figure_record = pad.get("figure")
    if isinstance(figure_record, dict) and (figure_record.get("segments") or figure_record.get("vertices")):
        local_shape = _shape_from_record(figure_record, tolerance_dbu)
        figure_name = str(pad.get("figure_name") or figure_record.get("obj_type") or "CONTOUR").upper()
        approximation = "exported local pad contour"
    else:
        bounds = pad.get("b_box") or pin.get("b_box")
        if not isinstance(bounds, (list, tuple)) or len(bounds) != 4:
            raise GeometryInputError("Pad is missing its local bounding box")
        x0, y0, x1, y1 = map(float, bounds)
        if x1 <= x0 or y1 <= y0:
            raise GeometryInputError("Pad has an empty local bounding box")
        local_shape = box(x0, y0, x1, y1)
        figure_name = str(pad.get("figure_name") or "BBOX").upper()
        approximation = "local pad bbox"
    angle = float(pin.get("rotation") or 0.0)
    local_shape = rotate(local_shape, angle, origin=(0, 0), use_radians=False)
    local_shape = shapely_translate(local_shape, center[0], center[1])
    return local_shape, f"{figure_name}: {approximation}"


def shapely_translate(geom, xoff: float, yoff: float):
    from shapely.affinity import translate
    return translate(geom, xoff=xoff, yoff=yoff)


@dataclass
class Obstacle:
    geometry: Any
    layer: str
    kind: str
    net: str | None
    source_id: str | None
    approximation: str | None = None


@dataclass
class BoardGeometry:
    dbu_per_mm: float
    etch_layers: list[str]
    boundary: Any
    keepouts: list[Obstacle] = field(default_factory=list)
    obstacles: list[Obstacle] = field(default_factory=list)
    pins_by_net: dict[str, list[dict[str, Any]]] = field(default_factory=dict)
    counts: Counter = field(default_factory=Counter)
    unknown_objects: list[dict[str, Any]] = field(default_factory=list)
    curve_tolerance_dbu: float = 10.0


def _path_obstacle(record: dict[str, Any], tolerance_dbu: float):
    segments = record.get("segments") or []
    points = path_points(segments, tolerance_dbu)
    width = float(record.get("width") or 0.0)
    if width <= 0:
        raise GeometryInputError("Path object has no positive width")
    return LineString(points).buffer(width / 2.0, quad_segs=8)


def _extract_net_objects(data: dict[str, Any], layers: list[str], tolerance_dbu: float):
    pins_by_net: dict[str, list[dict[str, Any]]] = {}
    obstacles: list[Obstacle] = []
    unknown: list[dict[str, Any]] = []
    counts: Counter = Counter()
    seen_ids: set[str] = set()
    for symbol in data.get("symbols") or []:
        symbol_type = str(symbol.get("type", "")).upper()
        if symbol_type == "MECHANICAL":
            bounds = symbol.get("b_box")
            if isinstance(bounds, list) and len(bounds) == 4:
                obstacles.append(Obstacle(box(*map(float, bounds)), "ALL", "mechanical", None, str(symbol.get("db_id")), "symbol bounding box"))
                counts["mechanical_bbox"] += 1
            else:
                unknown.append({"object_type": "mechanical_symbol", "object_id": symbol.get("db_id"), "reason": "missing bounding box"})
        for pin in symbol.get("pins") or []:
            net = pin.get("net")
            pin_id = str(pin.get("db_id") or f"{symbol.get('refdes')}:{pin.get('number')}")
            terminal = {
                "pin_id": pin_id,
                "refdes": symbol.get("refdes") or pin.get("component"),
                "number": str(pin.get("number", "")),
                "net_id": str(net) if net else None,
                "xy_dbu": list(_xy(pin.get("xy"), "pin xy")),
                "is_through": bool(pin.get("is_through", False)),
                "layers": [],
                "pad_ids": [],
            }
            pads = pin.get("pads") or []
            if not pads:
                unknown.append({"object_type": "pin", "object_id": pin_id, "reason": "pin has no pad geometry"})
            pin_pad_shapes = []
            for pad in pads:
                pad_layer = canonical_layer(pad.get("layer"), layers)
                if pad_layer not in layers:
                    unknown.append({"object_type": "pin_pad", "object_id": pad.get("db_id"), "reason": f"unknown pad layer {pad.get('layer')!r}"})
                    continue
                try:
                    shape, figure = _pad_shape(pin, pad, tolerance_dbu)
                except GeometryInputError as exc:
                    unknown.append({"object_type": "pin_pad", "object_id": pad.get("db_id"), "reason": str(exc)})
                    continue
                pin_pad_shapes.append((pad_layer, shape, pad, figure))
                counts["pin_pad_contour" if "exported local pad contour" in figure else "pin_pad_bbox"] += 1
                terminal["pad_ids"].append(str(pad.get("db_id") or pin_id))
                counts["pin_pad"] += 1
            if terminal["is_through"]:
                endpoints = [canonical_layer(value, layers) for value in (pin.get("start_end") or [])]
                endpoints = [value for value in endpoints if value in layers]
                if len(endpoints) >= 2:
                    lo, hi = sorted((layers.index(endpoints[0]), layers.index(endpoints[-1])))
                    conductive_layers = layers[lo:hi + 1]
                else:
                    conductive_layers = [layer for layer, _, _, _ in pin_pad_shapes]
                terminal["layers"].extend(conductive_layers)
                for pad_layer, shape, pad, figure in pin_pad_shapes:
                    occupied_layers = conductive_layers if len(pin_pad_shapes) == 1 else [pad_layer]
                    for occupied_layer in occupied_layers:
                        obstacles.append(Obstacle(shape, occupied_layer, "thrupin", str(net) if net else None, str(pad.get("db_id") or pin_id), f"rotated pad ({figure})"))
            else:
                for pad_layer, shape, pad, figure in pin_pad_shapes:
                    terminal["layers"].append(pad_layer)
                    obstacles.append(Obstacle(shape, pad_layer, "smdpin", str(net) if net else None, str(pad.get("db_id") or pin_id), f"rotated pad ({figure})"))
            terminal["layers"] = sorted(set(terminal["layers"]), key=layers.index)
            if net:
                pins_by_net.setdefault(str(net), []).append(terminal)
            counts["pin"] += 1
            seen_ids.add(pin_id)

    # Board copper in net branches is the authoritative snapshot for traces,
    # vias and poured shapes; pin copies are skipped because symbols carry pads.
    for net_record in data.get("nets") or []:
        net = str(net_record.get("name") or "")
        stack = list(net_record.get("branches") or [])
        while stack:
            node = stack.pop()
            if not isinstance(node, dict):
                continue
            kind = str(node.get("obj_type") or "").lower()
            if kind == "pin":
                continue
            if "children" in node and isinstance(node["children"], list):
                stack.extend(reversed(node["children"]))
            if not kind:
                continue
            if kind in {"path", "trace"}:
                try:
                    shape = _path_obstacle(node, tolerance_dbu)
                    for layer in _layer_set(node, layers):
                        obstacles.append(Obstacle(shape, layer, "line", net, str(node.get("db_id"))))
                    counts["path"] += 1
                except GeometryInputError as exc:
                    unknown.append({"object_type": kind, "object_id": node.get("db_id"), "net_id": net, "reason": str(exc)})
            elif kind == "via":
                pads = node.get("pads") or []
                via_shapes: list[tuple[str, Any]] = []
                for pad in pads:
                    layer = canonical_layer(pad.get("layer"), layers)
                    if layer not in layers:
                        continue
                    try:
                        shape, _ = _pad_shape(node, pad, tolerance_dbu)
                        via_shapes.append((layer, shape))
                    except GeometryInputError:
                        pass
                if not via_shapes:
                    unknown.append({"object_type": "via", "object_id": node.get("db_id"), "net_id": net, "reason": "via padstack geometry unavailable"})
                for layer, shape in via_shapes:
                    obstacles.append(Obstacle(shape, layer, "thruvia" if node.get("is_through") else "via", net, str(node.get("db_id")), "pad bbox"))
                counts["via"] += 1
            elif kind in {"shape", "copper_shape"}:
                try:
                    shape = _shape_from_record(node, tolerance_dbu)
                    for layer in _layer_set(node, layers):
                        obstacles.append(Obstacle(shape, layer, "shape", net, str(node.get("db_id"))))
                    counts["shape"] += 1
                except GeometryInputError as exc:
                    unknown.append({"object_type": kind, "object_id": node.get("db_id"), "net_id": net, "reason": str(exc)})
            elif kind not in {"tee", "branch"}:
                unknown.append({"object_type": kind, "object_id": node.get("db_id"), "net_id": net, "reason": "unsupported net object type"})
    return pins_by_net, obstacles, counts, unknown


def load_board_geometry(data: dict[str, Any], curve_tolerance_dbu: float = 10.0) -> BoardGeometry:
    meta = data.get("export_meta") or {}
    dbu = meta.get("dbu_per_user_unit")
    units = str(meta.get("source_units") or "").lower()
    if dbu is None or not math.isfinite(float(dbu)) or float(dbu) <= 0:
        raise GeometryInputError("Geometry metadata has no positive dbu_per_user_unit")
    if units not in {"mm", "millimeter", "millimeters"}:
        raise GeometryInputError(f"Geometry source units must be mm, got {units!r}")
    layers = etch_layers_from_geometry(data)
    keepin = data.get("keepin_route") or []
    if isinstance(keepin, dict):
        keepin = [keepin]
    boundary_shapes = []
    for record in keepin:
        if str(record.get("layer", "")).upper().endswith("/ALL") or record.get("layer") == "ALL":
            try:
                boundary_shapes.append(_shape_from_record(record, curve_tolerance_dbu))
            except GeometryInputError as exc:
                raise GeometryInputError(f"Invalid route keepin {record.get('db_id')}: {exc}") from exc
    if not boundary_shapes:
        raise GeometryInputError("No usable ROUTE KEEPIN/ALL geometry was exported")
    boundary = make_valid(unary_union(boundary_shapes))
    keepouts: list[Obstacle] = []
    keepout_rows = data.get("keepout_route") or []
    if isinstance(keepout_rows, dict):
        keepout_rows = [keepout_rows]
    unknown: list[dict[str, Any]] = []
    for record in keepout_rows:
        try:
            shape = _shape_from_record(record, curve_tolerance_dbu)
            targets = _layer_set(record, layers)
            if not targets:
                unknown.append({"object_type": "route_keepout", "object_id": record.get("db_id"), "reason": f"unknown layer {record.get('layer')!r}"})
            for layer in targets:
                keepouts.append(Obstacle(shape, layer, "keepout", None, str(record.get("db_id")), "exported curved boundary discretized" if any(str(s.get("obj_type", "")).lower() == "arc" for s in record.get("segments") or []) else None))
        except GeometryInputError as exc:
            unknown.append({"object_type": "route_keepout", "object_id": record.get("db_id"), "reason": str(exc)})
    pins, obstacles, counts, object_unknown = _extract_net_objects(data, layers, curve_tolerance_dbu)
    unknown.extend(object_unknown)
    return BoardGeometry(
        dbu_per_mm=float(dbu), etch_layers=layers, boundary=boundary,
        keepouts=keepouts, obstacles=obstacles, pins_by_net=pins,
        counts=counts, unknown_objects=unknown,
        curve_tolerance_dbu=float(curve_tolerance_dbu),
    )


def polygon_components(geom) -> list[Polygon]:
    if geom is None or geom.is_empty:
        return []
    if geom.geom_type == "Polygon":
        return [geom]
    if geom.geom_type in {"MultiPolygon", "GeometryCollection"}:
        result: list[Polygon] = []
        for child in geom.geoms:
            result.extend(polygon_components(child))
        return result
    return []


def geometry_to_mm(geom, dbu_per_mm: float) -> list[dict[str, Any]]:
    scale = 1.0 / dbu_per_mm
    out = []
    for poly in polygon_components(geom):
        out.append({
            "outer": [[round(x * scale, 8), round(y * scale, 8)] for x, y in poly.exterior.coords],
            "holes": [
                [[round(x * scale, 8), round(y * scale, 8)] for x, y in ring.coords]
                for ring in poly.interiors
            ],
        })
    return out


def geometry_to_dbu(geom) -> list[dict[str, Any]]:
    out = []
    for poly in polygon_components(geom):
        out.append({
            "outer": [[round(x, 4), round(y, 4)] for x, y in poly.exterior.coords],
            "holes": [[[round(x, 4), round(y, 4)] for x, y in ring.coords] for ring in poly.interiors],
        })
    return out
