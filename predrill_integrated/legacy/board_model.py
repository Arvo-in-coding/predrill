"""Current BRD JSON -> millimetre geometry; no external layer assignment."""
from __future__ import annotations
from collections import defaultdict
import importlib.util
import math
from pathlib import Path
from shapely.affinity import scale as rescale
from shapely.geometry import Point
from shapely.ops import unary_union


def dependency(name):
    modules = {
        'routing_v5.reference.geometry': 'geometry_shapes',
        'routing_v5.model': 'native_copper',
    }
    return importlib.import_module(modules[name])


class Rules:
    def __init__(self, data):
        if data['export_meta']['units'] != 'mm':
            raise ValueError('Only verified millimetre Constraint Manager exports are supported')
        self.spacing = {r['name']: r['properties'] for r in data['spacing_csets']}
        self.physical = {r['name']: r['properties'] for r in data['physical_csets']}
        self.sm = {r['net']: r.get('spacing_cset') or 'DEFAULT' for r in data['net_to_spacing_cset']}
        self.pm = {r['net']: r.get('physical_cset') or 'DEFAULT' for r in data['net_to_cset']}
        self.used = {}

    def value(self, net, rule, layer, *, physical=False):
        profiles, mapping = (self.physical, self.pm) if physical else (self.spacing, self.sm)
        name = mapping.get(net, 'DEFAULT')
        if name not in profiles or 'DEFAULT' not in profiles:
            raise ValueError('Unknown constraint set: ' + name)
        value = profiles[name].get(rule, {}).get(layer)
        if value is None:
            value = profiles['DEFAULT'].get(rule, {}).get(layer)
        if value is None:
            raise ValueError(f'Missing constraint {net}/{rule}/{layer}')
        result = float(value)
        if not math.isfinite(result) or result < 0:
            raise ValueError('Invalid constraint value')
        self.used[(str(net), name, rule, layer)] = result
        return result

    def pair(self, net, other, rule, layer):
        return max(self.value(net, rule, layer), self.value(other, rule, layer))

    def width(self, net, layer):
        result = self.value(net, 'MIN_LINE_WIDTH', layer, physical=True)
        if result <= 0:
            raise ValueError('MIN_LINE_WIDTH must be positive')
        return result

    def audit(self):
        return [{'net': k[0], 'cset': k[1], 'rule': k[2], 'layer': k[3], 'mm': v}
                for k, v in sorted(self.used.items())]


def build(exports, *, geometry_tolerance_dbu=2.0):
    geo, native = exports['pcb_geometry.json'], exports['native_copper.json']
    scale = float(geo['export_meta']['dbu_per_user_unit'])
    if geo['export_meta']['source_units'] != 'millimeters' or not math.isfinite(scale) or scale <= 0:
        raise ValueError('Invalid geometry units or scale')
    if float(native['dbu_per_mm']) != scale:
        raise ValueError('Export scales disagree')
    helper = dependency('routing_v5.reference.geometry')
    parser = dependency('routing_v5.model').native_polygon
    layers = helper.etch_layers_from_geometry(geo)
    mm = lambda shape: rescale(shape, xfact=1/scale, yfact=1/scale, origin=(0, 0))
    keepins = geo['keepin_route']
    if isinstance(keepins, dict):
        keepins = [keepins]
    if not keepins:
        raise ValueError('A Route Keepin is required')
    boundaries = {}
    for layer in layers:
        polygons = [mm(helper._shape_from_record(r, geometry_tolerance_dbu)) for r in keepins
                    if r['layer'].split('/')[-1] in (layer, 'ALL')]
        if not polygons:
            raise ValueError('No Route Keepin for ' + layer)
        boundaries[layer] = unary_union(polygons)
    logical_pins = {f"{symbol['refdes']}.{pin['number']}": pin
                    for symbol in geo['symbols'] for pin in symbol['pins']}
    obstacles, pins, vias = [], {}, {}
    for obj in native['objects']:
        layer = obj['layer'].split('/')[-1]
        if layer not in layers:
            raise ValueError('Unknown native copper layer ' + layer)
        polys = [mm(parser(p, scale, tolerance=geometry_tolerance_dbu)[0]) for p in obj['polygons']]
        if not polys:
            raise ValueError('Empty native copper polygon')
        poly = unary_union(polys)
        kind = obj['kind']
        identity = f"{obj['refdes']}.{obj['number']}" if kind == 'pin' else obj['db_id']
        obstacles.append({'net': obj.get('net') or None, 'layer': layer, 'kind': kind,
                          'id': identity, 'geometry': poly})
        if kind == 'pin':
            pin = pins.setdefault(identity, {'id': identity, 'net': obj.get('net') or None,
                                             'anchors': {}, 'refdes': obj['refdes']})
            # Allegro's low-level path creator connects at the logical Pin origin.
            # An arbitrary interior copper point may pass DRC yet remain unrouted.
            # Keep native polygons for collisions, use the CAD Pin xy for joining.
            pin['anchors'][layer] = [v/scale for v in logical_pins[identity]['xy']]
        elif kind == 'via':
            via = vias.setdefault(identity, {'id': identity, 'net': obj.get('net') or None,
                                             'xy_mm': [v/scale for v in obj['xy']], 'layers': []})
            via['layers'].append(layer)
    # Old exports omit Shape records from native_copper; geometry has netted shapes.
    native_shapes = {r['id'] for r in obstacles if r['kind'] == 'shape'}
    for net in geo['nets']:
        for branch in net['branches']:
            for obj in branch.get('children', []):
                if obj['obj_type'] == 'shape' and obj['db_id'] not in native_shapes:
                    obstacles.append({'net': net['name'], 'layer': obj['layer'].split('/')[-1],
                                      'kind': 'shape', 'id': obj['db_id'],
                                      'geometry': mm(helper._shape_from_record(obj, geometry_tolerance_dbu))})
    for obj in geo['keepout_route']:
        selected = layers if obj['layer'].split('/')[-1] == 'ALL' else [obj['layer'].split('/')[-1]]
        for layer in selected:
            obstacles.append({'net': None, 'layer': layer, 'kind': 'keepout', 'id': obj['db_id'],
                              'geometry': mm(helper._shape_from_record(obj, geometry_tolerance_dbu))})
    return {'scale': scale, 'geometry_tolerance_dbu': geometry_tolerance_dbu, 'layers': layers, 'boundaries': boundaries, 'obstacles': obstacles,
            'pins': pins, 'vias': vias, 'geometry': geo, 'rules': Rules(exports['pcb_constraints_p85.json'])}


def tasks_from_board(board, via_plan, connector_refdes):
    """A spanning tree between actual disconnected Pin branches, using saved vias."""
    pin_groups = {}
    for net in board['geometry']['nets']:
        for bi, branch in enumerate(net['branches']):
            for obj in branch.get('children', []):
                if obj['obj_type'] == 'pin':
                    pin_groups[f"{obj['component']}.{obj['number']}"] = (net['name'], bi)
    terminals = {k: dict(v, anchors=dict(v['anchors'])) for k, v in board['pins'].items()}
    for planned in via_plan['vias']:
        pin = terminals[planned['target_id']]
        found = [v for v in board['vias'].values() if v['net'] == planned['net']
                 and math.dist(v['xy_mm'], planned['xy_mm']) <= 0.00021]
        if len(found) != 1:
            raise ValueError('Saved via missing or ambiguous: ' + planned['target_id'])
        for layer in found[0]['layers']:
            pin['anchors'][layer] = found[0]['xy_mm']
    by_net = defaultdict(list)
    for pin in terminals.values():
        if pin['net']:
            by_net[pin['net']].append(pin)
    tasks = []
    for net, pins in sorted(by_net.items()):
        if not any(p['refdes'] in connector_refdes for p in pins) or len(pins) < 2:
            continue
        parents = {p['id']: p['id'] for p in pins}
        def find(x):
            while parents[x] != x:
                x = parents[x]
            return x
        for a in pins:
            for b in pins:
                if a['id'] in pin_groups and pin_groups.get(a['id']) == pin_groups.get(b['id']):
                    parents[find(b['id'])] = find(a['id'])
        pairs = []
        for i, a in enumerate(pins):
            for b in pins[i+1:]:
                common = sorted(set(a['anchors']) & set(b['anchors']))
                distance = min((math.dist(a['anchors'][l], b['anchors'][l]) for l in common), default=math.inf)
                pairs.append((distance, a['id'], b['id'], a, b, common))
        for distance, _, _, a, b, common in sorted(pairs, key=lambda x: x[:3]):
            if find(a['id']) == find(b['id']):
                continue
            parents[find(b['id'])] = find(a['id'])
            tasks.append({'id': f"{net}:{a['id']}->{b['id']}", 'net': net,
                          'from_pin': a['id'], 'to_pin': b['id'],
                          'start_anchors': a['anchors'], 'goal_anchors': b['anchors'],
                          'anchors': {l: [a['anchors'][l], b['anchors'][l]] for l in common},
                          'distance_mm': distance if math.isfinite(distance) else None})
    return sorted(tasks, key=lambda t: (len(t['anchors']), t['distance_mm'] or 0, t['id']))
