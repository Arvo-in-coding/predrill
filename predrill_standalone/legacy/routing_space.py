"""Upstream offset corridors + legal-space triangulation; JSON in, JSON out."""
from __future__ import annotations
import math
from shapely.affinity import scale as rescale
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union
from board_model import dependency
from polygon_operations import build_feasible_poly, walk_corridor_ring


def allowed_region(board, task, layer, width, selected, margin=0.001):
    rules, net = board['rules'], task['net']
    key = (net, layer, width, margin)
    cache = board.setdefault('_allowed_cache', {})
    if key not in cache:
        cache[key] = _static_allowed(board, task, layer, width, margin)
    forbidden = []
    for route in selected:
        if route['layer'] == layer and route['net_id'] != net:
            gap = rules.pair(net, route['net_id'], 'LINE_TO_LINE_SPACING', layer)
            forbidden.append(LineString(route['points_mm']).buffer((width+route['width_mm'])/2 + gap + margin, quad_segs=24))
    return build_feasible_poly(cache[key], forbidden)


def _static_allowed(board, task, layer, width, margin):
    rules, net, forbidden = board['rules'], task['net'], []
    names = {'pin': 'LINE_TO_SMDPIN_SPACING', 'via': 'LINE_TO_THRUVIA_SPACING',
             'path': 'LINE_TO_LINE_SPACING', 'shape': 'LINE_TO_SHAPE_SPACING'}
    for obj in board['obstacles']:
        if obj['layer'] != layer or (net and obj['net'] == net):
            continue
        clearance = 0.0 if obj['kind'] == 'keepout' else rules.pair(net, obj['net'], names[obj['kind']], layer)
        forbidden.append(obj['geometry'].buffer(width/2 + clearance + margin, quad_segs=24))
    # Keepin already carries the board boundary policy; only the trace radius
    # and geometric/quantization margin are applied to its interior.
    inner = board['boundaries'][layer].buffer(-width/2-min(margin,1/board['scale']), quad_segs=24)
    return build_feasible_poly(inner, forbidden)


def route_pair(start, goal, allowed, *, width, clearance, scale, corridors=8):
    if corridors < 1:
        raise ValueError('Corridor routing requires a positive corridor count')
    start, goal = tuple(start), tuple(goal)
    for label, point in [('start', start), ('goal', goal)]:
        if not allowed.covers(Point(point)):
            return None, {'reason': label + '_blocked', 'distance_mm': Point(point).distance(allowed)}
    components = list(allowed.geoms) if allowed.geom_type == 'MultiPolygon' else [allowed]
    component = next((p for p in components if p.covers(Point(start))), None)
    if component is None or not component.covers(Point(goal)):
        return None, {'reason': 'disconnected_clearance_region'}
    # Clearance is baked into allowed. Avoid the upstream's second clearance
    # expansion: inset 0 is valid; further rings use wire pitch.
    for index in range(corridors):
        inset = component.buffer(-index*(width+clearance)-2/scale, join_style=2)
        rings = list(inset.geoms) if inset.geom_type == 'MultiPolygon' else [inset]
        for ring in rings:
            if ring.is_empty or ring.geom_type != 'Polygon':
                continue
            arc, _, _ = walk_corridor_ring(start, goal, ring)
            points = [start] + arc + [goal]
            quantized = [(round(x*scale)/scale, round(y*scale)/scale) for x,y in points]
            quantized = [p for i,p in enumerate(quantized) if i == 0 or p != quantized[i-1]]
            if len(quantized) > 1 and allowed.covers(LineString(quantized)):
                return quantized, {'algorithm': 'upstream_offset_corridor', 'slot': index, 'main_start_index': 1, 'main_end_index': len(quantized)-2}
    return None, {'reason': 'no_legal_corridor', 'algorithm': 'strict_corridor', 'corridors_tried': corridors}


def plan(board, tasks, *, corridors=8, progress=None):
    selected, blocked = [], []
    for index, task in enumerate(tasks):
        choices, failures = [], []
        for layer, (start, goal) in task['anchors'].items():
            try:
                width = board['rules'].width(task['net'], layer)
                gap = board['rules'].value(task['net'], 'LINE_TO_LINE_SPACING', layer)
                allowed = allowed_region(board, task, layer, width, selected)
                points, info = route_pair(start, goal, allowed, width=width, clearance=gap,
                                          scale=board['scale'], corridors=corridors)
                if points:
                    choices.append((LineString(points).length, layer, width, points, info))
                else:
                    failures.append({'layer': layer, **info})
            except ValueError as error:
                failures.append({'layer': layer, 'reason': 'invalid_geometry_or_rule', 'detail': str(error)})
        if choices:
            length, layer, width, points, info = min(choices, key=lambda row: row[:2])
            selected.append({'task_id': task['id'], 'net_id': task['net'], 'side': task['id'],
                             'from_pin': task['from_pin'], 'to_pin': task['to_pin'],
                             'layer': layer, 'width_mm': width, 'status': 'candidate',
                             'points_mm': points, 'points_dbu': [[round(v*board['scale']) for v in p] for p in points],
                             'length_mm': length, 'search': info})
        else:
            blocked.append({'task_id': task['id'], 'net': task['net'],
                            'reason': 'no_common_existing_layer' if not task['anchors'] else 'no_legal_route_found',
                            'attempts': failures})
        if progress:
            progress(index+1, len(tasks), len(selected), len(blocked), task['net'])
    return {'schema_version': 'brd_mesh_routes_v1', 'status': 'proposed_geometry', 'units': 'mm',
            'dbu_per_mm': board['scale'], 'task_count': len(tasks), 'selected_routes': selected,
            'blocked': blocked, 'external_layer_assignment_used': False,
            'routing_policy': 'connect_disconnected_pin_branches_on_common_existing_copper_layer',
            'constraint_audit': board['rules'].audit()}
