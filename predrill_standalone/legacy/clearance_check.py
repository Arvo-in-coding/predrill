"""Copper spacing checks shared with the dynamic via planner."""
from shapely.geometry import LineString

SAGITTA = 0.00001
RULE_NAMES = {'pin': 'LINE_TO_SMDPIN_SPACING', 'via': 'LINE_TO_THRUVIA_SPACING',
              'path': 'LINE_TO_LINE_SPACING', 'shape': 'LINE_TO_SHAPE_SPACING'}


def check_conductors(board, conductors, fixed_routes):
    """Independent full-length checks on copper, not just carrier centerlines."""
    failures, minimums = [], []
    for i, route in enumerate(conductors):
        line = LineString(route['points_mm'])
        width, net, layer = route['width_mm'], route['net_id'], route['layer']
        error=route.get('checking_sagitta_mm',SAGITTA)
        if not line.is_simple:
            failures.append(dict(route=route['id'], reason='self_intersection'))
        if not board['boundaries'][layer].covers(line.buffer(width/2+error, quad_segs=32)):
            failures.append(dict(route=route['id'], reason='outside_keepin'))
        for obstacle in board['obstacles']:
            if obstacle['layer'] != layer or (net and obstacle['net'] == net):
                continue
            required = 0 if obstacle['kind'] == 'keepout' else board['rules'].pair(
                net, obstacle['net'], RULE_NAMES[obstacle['kind']], layer)
            measured = line.distance(obstacle['geometry'])-width/2-error
            minimums.append((measured-required, route['id'], str(obstacle['id']), measured, required))
            if measured < required-1e-7:
                failures.append(dict(route=route['id'], obstacle=obstacle['id'],
                                     reason='static_clearance', measured_mm=measured, required_mm=required))
        for other in fixed_routes + conductors[:i]:
            if other['layer'] != layer or other['net_id'] == net:
                continue
            required = board['rules'].pair(net, other['net_id'], 'LINE_TO_LINE_SPACING', layer)
            measured = line.distance(LineString(other['points_mm']))-(width+other['width_mm'])/2-error-other.get('checking_sagitta_mm',SAGITTA)
            minimums.append((measured-required, route['id'], other.get('id', other.get('task_id')), measured, required))
            if measured < required-1e-7:
                failures.append(dict(route=route['id'], other=other.get('id', other.get('task_id')),
                                     reason='route_clearance', measured_mm=measured, required_mm=required))
    nearest = sorted(minimums, key=lambda row: row[0])[:10]
    return dict(passed=not failures, failures=failures,
                tightest_checks=[dict(margin_mm=x[0], route=x[1], other=x[2], measured_mm=x[3], required_mm=x[4]) for x in nearest],
                sampling_sagitta_mm=SAGITTA, native_drc_run=False)
