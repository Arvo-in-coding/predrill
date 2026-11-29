"""Find new row vias from the current geometry and Constraint Manager data."""
from collections import Counter, defaultdict
import math

import numpy as np
from shapely.geometry import Point, LineString, mapping
from shapely.ops import unary_union

from board_model import build, dependency
from routing_space import allowed_region
from clearance_check import check_conductors

VIA_SPACING = {'pin':'SMDPIN_TO_THRUVIA_SPACING', 'via':'THRUVIA_TO_THRUVIA_SPACING',
               'path':'LINE_TO_THRUVIA_SPACING', 'shape':'SHAPE_TO_THRUVIA_SPACING'}


def pin_rows(geometry, components):
    """Discover only configured connector main pad banks from physical Pin data."""
    symbols = {s['refdes']:s for s in geometry['symbols']}
    unknown = set(components)-symbols.keys()
    if unknown:
        raise ValueError('Requested components are absent: '+str(sorted(unknown)))
    scale = geometry['export_meta']['dbu_per_user_unit']
    rows, skipped = [], [
        dict(pin_id=ref+'.'+pin['number'],reason='outside_connector_scope')
        for ref,symbol in sorted(symbols.items()) if ref not in components
        for pin in symbol['pins']]
    for ref in sorted(components):
        symbol = symbols[ref]
        definitions = Counter(p['name'] for p in symbol['pins'])
        largest = max(definitions.values())
        banks = {name for name,count in definitions.items() if count == largest}
        grouped = defaultdict(list)
        for pin in symbol['pins']:
            identity = ref+'.'+pin['number']
            if pin['name'] in banks and not pin['is_through']:
                grouped[pin['rel_xy'][1]].append(pin)
            if not pin.get('net'):
                skipped.append(dict(pin_id=identity,reason='no_net'))
            elif pin['is_through']:
                skipped.append(dict(pin_id=identity,reason='existing_through_pin'))
            elif pin['name'] not in banks:
                skipped.append(dict(pin_id=identity,reason='outside_main_pin_bank'))
        for row_id,physical_pins in sorted(grouped.items()):
            physical_pins.sort(key=lambda p:(p['rel_xy'][0],p['number']))
            pins=[p for p in physical_pins if p.get('net')]
            if not pins:continue
            if len(physical_pins)<2:
                raise ValueError(f'{ref}/{row_id}: cannot infer a row direction from fewer than two Pins')
            physical_points = np.array([p['xy'] for p in physical_pins],dtype=float)/scale
            tangent = physical_points[-1]-physical_points[0]
            tangent /= np.linalg.norm(tangent)
            normal = np.array([-tangent[1],tangent[0]])
            side = float(normal@(physical_points.mean(axis=0)-np.array(symbol['xy'])/scale))
            if abs(side)<1/scale:
                raise ValueError(f'{ref}/{row_id}: row has no physical outward side')
            if side<0:normal=-normal
            rows.append(dict(group_id=ref,row_id=str(row_id),pins=pins,
                             tangent=tangent,outward=normal,
                             physical_pitch=float(np.median(np.diff(physical_points@tangent))),
                             points=np.array([p['xy'] for p in pins],dtype=float)/scale))
    if not rows:
        raise ValueError('No connected surface-mount Pin rows found')
    return rows,skipped


def _with_vias(board, vias, diameter):
    obstacles = [dict(id=v['id'],net=v['net'],layer=layer,kind='via',
                      geometry=Point(v['xy_mm']).buffer(diameter/2,quad_segs=128))
                 for v in vias for layer in board['layers']]
    return dict(board,obstacles=board['obstacles']+obstacles,_allowed_cache={})


def _via_area(board,net,radius,necks,grid):
    region = None
    for keepin in board['boundaries'].values():
        inner = keepin.buffer(-radius-grid,quad_segs=128)
        region = inner if region is None else region.intersection(inner)
    blocked = []
    for obj in board['obstacles']:
        if obj['kind']=='keepout':gap=0
        elif obj['net']==net:gap=0
        else:gap=board['rules'].pair(net,obj['net'],VIA_SPACING[obj['kind']],obj['layer'])
        blocked.append(obj['geometry'].buffer(radius+gap+grid,quad_segs=128))
    for neck in necks:
        if neck['net_id']==net:continue
        gap=board['rules'].pair(net,neck['net_id'],'LINE_TO_THRUVIA_SPACING',neck['layer'])
        blocked.append(LineString(neck['points_mm']).buffer(radius+neck['width_mm']/2+gap+grid,quad_segs=128))
    return region.difference(unary_union(blocked))


def _intervals(geometry,base,normal):
    if geometry.is_empty:return []
    if geometry.geom_type=='LineString':
        values=[float((np.array(p)-base)@normal) for p in geometry.coords]
        return [(min(values),max(values))]
    if hasattr(geometry,'geoms'):
        return [interval for part in geometry.geoms for interval in _intervals(part,base,normal)]
    return []


def select_padstack(geometry, constraints, rows):
    """Select the smallest compatible common through via from current-board data."""
    scale=geometry['export_meta']['dbu_per_user_unit']
    layers={'ETCH/'+name for name in dependency('routing_v5.reference.geometry').etch_layers_from_geometry(geometry)}
    sets={c['name']:c['properties'] for c in constraints['physical_csets']}
    mapping={r['net']:r.get('physical_cset') or 'DEFAULT' for r in constraints['net_to_cset']}
    allowed=None; audits=[]
    for net in sorted({p['net'] for row in rows for p in row['pins']}):
        name=mapping.get(net,'DEFAULT'); props=sets[name]
        permitted=props.get('VIA_LIST',sets.get('DEFAULT',{}).get('VIA_LIST'))
        if permitted is not None:
            if not isinstance(permitted,list) or not all(isinstance(v,str) for v in permitted):
                raise ValueError('VIA_LIST must be a list of Padstack names: '+name)
            allowed=set(permitted) if allowed is None else allowed.intersection(permitted)
        audits.append(dict(net=net,physical_cset=name,via_list=permitted,
                           source='board_padstacks' if permitted is None else 'constraint_manager'))
    candidates=[]
    for stack in geometry['padstacks']:
        if allowed is not None and stack['name'] not in allowed:continue
        pads=[p for p in stack['pads'] if p['type']=='REGULAR' and p['layer'].startswith('ETCH/')]
        if not stack['is_through'] or stack['drill_diameter']<=0 or not pads:continue
        if {p['layer'] for p in pads} != layers:continue
        if any(p['figure_name']!='CIRCLE' for p in pads):continue
        diameter=max(max(p['b_box'][2]-p['b_box'][0],p['b_box'][3]-p['b_box'][1]) for p in pads)
        if diameter<=stack['drill_diameter']:continue
        candidates.append((diameter,stack['drill_diameter'],stack['name']))
    if not candidates:
        raise ValueError('No common permitted circular through-via Padstack for these connector Nets')
    diameter,drill,name=min(candidates)
    return name,dict(selected=name,land_diameter_mm=diameter/scale,drill_diameter_mm=drill/scale,
                    policy='smallest_land_then_drill_then_name',net_rules=audits)


def plan_vias(geometry, native_copper, constraints, *, components, padstack_name=None,
              connection_layer=None, maximum_outward_mm=None):
    """Recompute every candidate from three current-board export documents.

    No stored via coordinates, seed files, prior plans or process caches are read.
    Unknown/blocked rows remain explicit and cannot be reported as complete.
    """
    if maximum_outward_mm is not None and (not math.isfinite(maximum_outward_mm) or maximum_outward_mm<=0):
        raise ValueError('maximum_outward_mm must be finite and positive')
    board=build({'pcb_geometry.json':geometry,'native_copper.json':native_copper,
                 'pcb_constraints_p85.json':constraints},geometry_tolerance_dbu=.05)
    rows,skipped=pin_rows(geometry,components)
    selection=None
    if padstack_name is None:
        padstack_name,selection=select_padstack(geometry,constraints,rows)
    stacks=[p for p in geometry['padstacks'] if p['name']==padstack_name]
    if len(stacks)!=1:raise ValueError('Expected one real via Padstack: '+padstack_name)
    stack=stacks[0];scale=board['scale'];grid=1/scale
    lands=[p for p in stack['pads'] if p['type']=='REGULAR' and p['layer'].startswith('ETCH/')]
    if not stack['is_through'] or not lands or any(p['figure_name']!='CIRCLE' for p in lands):
        raise ValueError('Predrill requires a through Padstack with circular lands')
    diameter=max(max(p['b_box'][2]-p['b_box'][0],p['b_box'][3]-p['b_box'][1])/scale for p in lands)
    radius=diameter/2
    requested_layer=connection_layer
    all_pin_copper=[o for o in board['obstacles'] if o['kind']=='pin']
    vias,necks,reports,blocked=[],[],[],[]
    for row in rows:
        pins=row['pins'];points=row['points'];tangent=row['tangent'];normal=row['outward']
        ids=[row['group_id']+'.'+p['number'] for p in pins];nets=[p['net'] for p in pins]
        layers=set.intersection(*[{o['layer'] for o in all_pin_copper if o['id']==key} for key in ids])
        if requested_layer is None:
            if len(layers)!=1:
                raise ValueError('Pin row must have one unambiguous copper layer: '+str(ids))
            connection_layer=next(iter(layers))
        else:
            connection_layer=requested_layer
        copper={o['id']:o for o in all_pin_copper if o['layer']==connection_layer}
        bounds=board['boundaries'][connection_layer].bounds
        search_distance=maximum_outward_mm if maximum_outward_mm is not None else math.hypot(bounds[2]-bounds[0],bounds[3]-bounds[1])
        if any(identity not in copper for identity in ids):
            raise ValueError('A requested Pin lacks exact copper on '+connection_layer)
        if any(copper[key]['net']!=net for key,net in zip(ids,nets)):
            raise ValueError('Logical and physical Pin Nets disagree')
        working=_with_vias(board,vias,diameter)
        widths=[board['rules'].width(net,connection_layer) for net in nets]
        separation=max(board['rules'].pair(a,b,'THRUVIA_TO_THRUVIA_SPACING',layer)
                       for a,b in zip(nets,nets[1:] or nets) for layer in board['layers'])
        pin_pitch=row['physical_pitch']
        pitch=max(pin_pitch,diameter+separation+grid)
        coordinates=points@tangent
        along=coordinates.mean()+(np.arange(len(pins))-(len(pins)-1)/2)*pitch
        depth=max(float(np.max(np.array(copper[key]['geometry'].convex_hull.exterior.coords)@normal)) for key in ids)+radius+grid
        bases=[tangent*x+normal*depth for x in along]
        areas={net:_via_area(working,net,radius,necks,grid) for net in set(nets)}
        ranges=[(0.,search_distance)]
        for base,net in zip(bases,nets):
            ray=LineString([base,base+normal*search_distance])
            options=_intervals(ray.intersection(areas[net]),base,normal)
            ranges=[(max(a,c),min(b,d)) for a,b in ranges for c,d in options if max(a,c)<=min(b,d)]
        allowed=[allowed_region(working,{'net':net},connection_layer,width,necks,margin=grid)
                 for net,width in zip(nets,widths)]
        chosen=None
        for low,high in sorted(ranges):
            for tick in range(max(0,math.ceil(low/grid)),math.floor(high/grid)+1):
                positions=[np.round((base+normal*(tick*grid))*scale)/scale for base in bases]
                if not all(areas[net].covers(Point(p)) and area.covers(LineString([anchor,p]))
                           for p,anchor,net,area in zip(positions,points,nets,allowed)):
                    continue
                trial_vias=[dict(id='via:'+key,target_id=key,group_id=row['group_id'],row_id=row['row_id'],
                    net=net,xy_mm=p.tolist(),padstack_name=padstack_name,escape_entry=dict(xy_mm=p.tolist(),layer='ETCH/'+connection_layer))
                    for key,net,p in zip(ids,nets,positions)]
                trial_necks=[dict(id='segment:'+key,from_target_id=key,to_via_id='via:'+key,
                    net=net,net_id=net,layer=connection_layer,width_mm=width,checking_sagitta_mm=0.,
                    points_mm=[anchor.tolist(),p.tolist()])
                    for key,net,width,anchor,p in zip(ids,nets,widths,points,positions)]
                check=check_conductors(_with_vias(board,vias+trial_vias,diameter),necks+trial_necks,[])
                if check['passed']:
                    chosen=(trial_vias,trial_necks,tick*grid);break
            if chosen:break
        if chosen is None:
            blocked.append(dict(group_id=row['group_id'],row_id=row['row_id'],pin_ids=ids,
                                reason='No common legal row position and Pin-to-Via necks'))
            continue
        selected,segments,travel=chosen
        vias.extend(selected);necks.extend(segments)
        reports.append(dict(group_id=row['group_id'],row_id=row['row_id'],pin_ids=ids,
                            pitch_mm=pitch,connection_layer=connection_layer,search_distance_mm=search_distance,additional_outward_mm=travel,
                            maximum_line_deviation_mm=float(np.ptp(np.array([v['xy_mm'] for v in selected])@normal))))
    for neck in necks:neck['layer']='ETCH/'+neck['layer']
    return dict(schema_version='straight_row_via_output_v1',module='automatic_current_board_vias',
        status='blocked' if blocked else 'proposed_geometry',units='mm',vias=vias,local_segments=necks,
        copper=[dict(id=obj['id'],net=obj['net'],layer=obj['layer'],geometry=mapping(obj['geometry'])) for obj in all_pin_copper],
        rows=reports,blocked_rows=blocked,skipped_pins=skipped,
        padstack=dict(name=padstack_name,drill_diameter_mm=stack['drill_diameter']/scale,land_diameter_mm=diameter),
        rules_audit=board['rules'].audit(),padstack_selection=selection,input_policy=dict(
            decision_files=['pcb_geometry.json','native_copper.json','pcb_constraints_p85.json'],
            target_scope='connector_main_pin_banks',connector_refdes=sorted(components),
            saved_initial_positions_used=False,previous_plan_used=False,spacing_margin_mm=grid))
