"""Build copper internally from current geometry; never read a copper file."""
from shapely.affinity import rotate, translate, scale as rescale
from shapely.geometry import Point, Polygon, LineString, box
from shapely.ops import unary_union
from board_model import dependency


def path_copper(record):
    """Fixed paths are open, and each LINE/ARC carries its own width."""
    helper = dependency('routing_v5.reference.geometry')
    parts = []
    for segment in record['segments']:
        width = float(segment['width'])
        if width <= 0:
            raise ValueError('Fixed copper segment must have positive width')
        if segment['obj_type'] == 'line':
            points = segment['start_end']
        elif segment['obj_type'] == 'arc':
            points = helper._arc_points(segment, .05)
        else:
            raise ValueError('Unsupported fixed copper segment: '+segment['obj_type'])
        parts.append(LineString(points).buffer(width/2, quad_segs=256))
    if not parts:
        raise ValueError('Fixed path has no segments')
    return unary_union(parts)


def from_geometry(geometry):
    helper = dependency('routing_v5.reference.geometry')
    scale = geometry['export_meta']['dbu_per_user_unit']
    stacks = {s['name']: s for s in geometry['padstacks']}
    objects, approximations = [], []

    def polygon_record(poly):
        return dict(vertices=[[list(p), 0] for p in list(poly.exterior.coords)[:-1]],
                    area=poly.area / scale**2,
                    holes=[polygon_record(Polygon(r))
                           for r in poly.interiors])

    def emit(shape, **fields):
        if shape.is_empty or not shape.is_valid:
            raise ValueError('Invalid copper geometry: ' + str(fields))
        parts = [shape] if shape.geom_type == 'Polygon' else list(shape.geoms)
        objects.append(dict(fields, polygons=[polygon_record(p) for p in parts]))

    def pads(obj, kind, net, refdes=None):
        definition = stacks[obj['name']]
        for pad in obj['pads']:
            if not pad['layer'].startswith('ETCH/') or pad['type'] != 'REGULAR':
                continue
            definition_layer = pad['layer']
            if obj.get('is_mirrored', False):
                layers = helper.etch_layers_from_geometry(geometry)
                definition_layer = 'ETCH/' + layers[::-1][layers.index(pad['layer'].split('/')[-1])]
            defs = [p for p in definition['pads'] if p['layer'] == definition_layer and p['type'] == 'REGULAR']
            if len(defs) != 1:
                raise ValueError('Missing or ambiguous pad definition: ' + obj['name'])
            source = defs[0]
            figure = source.get('figure')
            bounds = source['b_box']
            if figure and (figure.get('segments') or figure.get('vertices')):
                local = helper._shape_from_record(figure, .05)
            elif source['figure_name'] == 'CIRCLE':
                x0,y0,x1,y1 = bounds
                local = Point((x0+x1)/2,(y0+y1)/2).buffer((x1-x0)/2, quad_segs=256)
            elif source['figure_name'] in ('SQUARE', 'RECTANGLE', 'RECTANGULAR'):
                local = box(*bounds)
            else:
                # Instance bbox is already oriented. Do not rotate it again.
                shape = translate(box(*pad['b_box']), *obj['xy'])
                approximations.append(dict(id=obj['db_id'], layer=pad['layer'],
                                           type=source['figure_name'], method='conservative_instance_bbox'))
                local = None
            if local is not None:
                if obj.get('is_mirrored', False):
                    local = rescale(local, xfact=-1, yfact=1, origin=(0,0))
                shape = translate(rotate(local, obj.get('rotation',0), origin=(0,0)), *obj['xy'])
            fields = dict(db_id=obj['db_id'],kind=kind,layer=pad['layer'],net=net)
            if kind == 'pin':fields.update(refdes=refdes,number=obj['number'])
            else:fields.update(xy=obj['xy'],name=obj['name'])
            emit(shape, **fields)

    for symbol in geometry['symbols']:
        for pin in symbol['pins']:
            pads(dict(pin,is_mirrored=symbol.get('is_mirrored',False)), 'pin', pin.get('net'), symbol['refdes'])
    seen = set()
    for net in geometry['nets']:
        for branch in net['branches']:
            for obj in branch.get('children', []):
                kind = obj['obj_type']
                if kind == 'pin' or obj['db_id'] in seen:continue
                seen.add(obj['db_id'])
                if kind == 'via':pads(obj, 'via', net['name'])
                elif kind in ('path','shape'):
                    shape = (path_copper(obj) if kind == 'path'
                             else helper._shape_from_record(obj,.05))
                    emit(shape,db_id=obj['db_id'],kind=kind,layer=obj['layer'],net=net['name'])
                else:raise ValueError('Unsupported net copper object: '+kind)
    return dict(dbu_per_mm=scale, objects=objects), approximations
