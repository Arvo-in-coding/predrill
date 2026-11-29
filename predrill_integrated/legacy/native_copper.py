from pathlib import Path
from collections import Counter, defaultdict
import json, math
import numpy as np
from shapely import make_valid
from shapely.geometry import Polygon
from shapely.ops import unary_union
from geometry_shapes import BoardGeometry, Obstacle, _shape_from_record, etch_layers_from_geometry


def load(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def write(run_dir, name, data):
    (run_dir/name).write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')

def native_ring(vertices, tol=2.0):
    """把 Cadence 原生多边形边界离散为源板 DBU 点。

    顶点 radius 描述前一顶点到当前顶点的圆弧；正负号选择圆的一侧，不直接表示顺/逆时针。
    按既有弦高公差 tol 分段，保留端点；半圆选择不唯一、弦长或象限不合法时拒绝输入。"""
    if not math.isfinite(tol) or tol <= 0:
        raise ValueError("geometry_tolerance_dbu must be finite and positive")
    points=[]
    for i,(end,rad) in enumerate(vertices):
        start=vertices[i-1][0]
        a,b=np.array(start,dtype=float),np.array(end,dtype=float)
        if not points:points.append(tuple(a))
        if not rad or np.linalg.norm(a-b)<1e-8:
            points.append(tuple(b));continue
        radius=abs(float(rad)); delta=b-a; length=float(np.linalg.norm(delta))
        if length>2*radius+2:raise ValueError('native arc chord exceeds diameter')
        mid=(a+b)/2; perpendicular=np.array([-delta[1],delta[0]])/length
        offset=math.sqrt(max(0,radius*radius-length*length/4))
        options=[]
        for center in [mid+offset*perpendicular,mid-offset*perpendicular]:
            a0=math.atan2(*(a-center)[::-1]); a1=math.atan2(*(b-center)[::-1])
            sweep=(a1-a0+math.pi)%(2*math.pi)-math.pi
            mid_x=math.cos(a0+sweep/2)
            if (rad>0 and mid_x<1e-7) or (rad<0 and mid_x>-1e-7):
                options.append((center,a0,sweep))
        if len(options)!=1:
            if radius-offset<=tol+0.01:
                points.append(tuple(b));continue
            raise ValueError(f'ambiguous native arc: {start} {end} {rad}')
        center,a0,sweep=options[0]
        if abs(sweep)>math.pi/2+0.004:raise ValueError('native arc exceeds quadrant')
        n=max(1,math.ceil(abs(sweep)/(2*math.acos(max(-1,1-tol/radius)))))
        for j in range(1,n):
            angle=a0+sweep*j/n
            points.append((center[0]+radius*math.cos(angle),center[1]+radius*math.sin(angle)))
        points.append(tuple(b))
    return points

def native_polygon(record, scale, *, tolerance=2.0):
    """从原生边界、圆弧和内孔构建真实铜多边形，并返回面积审计。

    坐标始终留在 DBU；导出的 area 是 mm²，用 scale² 对齐后比较。
    误差界限保留弦高与整数坐标量化余量，孔洞先扣除；面积不符时停止，而不是用 bbox 代替。"""
    poly=make_valid(Polygon(native_ring(record['vertices'], tol=tolerance)))
    if record.get('holes'):
        poly=poly.difference(unary_union([native_polygon(h, scale, tolerance=tolerance)[0] for h in record['holes']]))
    exact=abs(record['area'])*scale**2
    error=abs(poly.area-exact)
    # Chord sagitta plus native integer quantization bounds the area error.
    limit=poly.length*(tolerance+1.5)+20
    if error>limit:raise ValueError(f'native area mismatch {error} > {limit}')
    return poly,{'native_area_mm2':exact/scale**2,'parsed_area_mm2':poly.area/scale**2,'absolute_error_mm2':error/scale**2,'limit_mm2':limit/scale**2}

def _build_keepouts(geometry, layers, tolerance):
    """按导出层顺序展开 ALL 层禁布区。
    禁布多边形仍使用源 DBU 和当前 tolerance；不自行猜测或变更适用层。"""
    keepouts = []
    for record in geometry['keepout_route']:
        layer = record['layer'].split('/')[-1]
        for etch_layer in layers if layer == 'ALL' else [layer]:
            keepouts.append(Obstacle(
                _shape_from_record(record, tolerance),
                etch_layer, 'keepout', None, record['db_id'],
            ))
    return keepouts


def _build_native_copper(geometry, native, scale, tolerance):
    """解析全局坐标的原生铜，建立障碍、Pin 终端和逐多边形面积审计。

    Pin 身份来自 Refdes.PinNumber；其坐标取真实几何导出，Net/铜层取对应原生铜记录。
    保持对象和多边形顺序，避免审计、终端列表和后续搜索并列选择漂移。"""
    obstacles = []
    audits = []
    copper = {}
    terminals = defaultdict(list)
    pin_by_id = {}
    pins = {
        f'{symbol["refdes"]}.{pin["number"]}': pin
        for symbol in geometry['symbols']
        for pin in symbol['pins']
    }

    for obj in native['objects']:
        shapes = []
        for polygon in obj['polygons']:
            poly, audit = native_polygon(polygon, scale, tolerance=tolerance)
            shapes.append(poly)
            audits.append({
                'object': obj['db_id'],
                'kind': obj['kind'],
                'layer': obj['layer'],
                **audit,
            })

        shape = unary_union(shapes)
        layer = obj['layer'].split('/')[-1]
        net = obj.get('net') or None
        identity = (
            f'{obj["refdes"]}.{obj["number"]}'
            if obj['kind'] == 'pin' else obj['db_id']
        )
        kind = {'pin': 'smdpin', 'via': 'thruvia', 'path': 'line'}[obj['kind']]
        obstacles.append(Obstacle(
            shape, layer, kind, net, identity,
            f'native world copper; arc sagitta <={tolerance:g} DBU',
        ))
        copper[(identity, layer)] = shape

        if obj['kind'] == 'pin':
            pin = pins[identity]
            terminal = {
                'pin_id': identity,
                'refdes': obj['refdes'],
                'number': obj['number'],
                'net_id': net,
                'xy_dbu': pin['xy'],
                'layers': [layer],
                'pad_ids': [identity],
            }
            pin_by_id[identity] = terminal
            if net:
                terminals[net].append(terminal)

    return obstacles, audits, copper, terminals, pin_by_id


def _collect_branch_objects(geometry, obstacles, tolerance):
    """收集已有孔与分支连接关系，并把分支 Shape 追加到 obstacles。

    obstacles 是调用方传入的可变列表，原生铜在前、分支 Shape 在后；没有复制或清空它。
    Path 铜已由原生铜解析成 line 障碍，这里仍保留 path_ids，供连接关系消费。"""
    vias = []
    connections = []
    for net in geometry['nets']:
        for branch in net['branches']:
            children = branch.get('children', [])
            for obj in children:
                if obj['obj_type'] == 'shape':
                    # Standard fresh export Shapes are already world coordinates.
                    obstacles.append(Obstacle(
                        _shape_from_record(obj, tolerance),
                        obj['layer'].split('/')[-1],
                        'shape', net['name'], obj['db_id'],
                    ))
                elif obj['obj_type'] == 'via':
                    vias.append({
                        'id': obj['db_id'],
                        'net': net['name'],
                        'xy_dbu': obj['xy'],
                        'padstack': obj['name'],
                        'layers': [pad['layer'].split('/')[-1] for pad in obj['pads']],
                        'source': 'existing',
                        'branch_id': branch['db_id'],
                    })
            connections.append({
                'net': net['name'],
                'branch_id': branch['db_id'],
                'pin_ids': [
                    f'{obj["component"]}.{obj["number"]}'
                    for obj in children if obj['obj_type'] == 'pin'
                ],
                'via_ids': [
                    obj['db_id'] for obj in children if obj['obj_type'] == 'via'
                ],
                'path_ids': [
                    obj['db_id'] for obj in children if obj['obj_type'] == 'path'
                ],
            })
    return vias, connections


def _write_native_geometry_audit(run_dir, native, audits, obstacles, tolerance):
    """写原生几何审计，沿用现有 schema、对象顺序和空审计失败行为。
    面积审计是输入几何可信性的证据；它不能代替 CAD 对已写板对象执行 DRC。"""
    write(run_dir, 'reports/native_geometry_audit.json', {
        'schema_version': 'v5_routing_v1',
        'run_id': run_dir.name,
        'native_objects': dict(Counter(obj['kind'] for obj in native['objects'])),
        'native_polygon_count': len(audits),
        'max_area_error_mm2': max(audit['absolute_error_mm2'] for audit in audits),
        'arc_sagitta_dbu': tolerance,
        'area_checks': audits,
        'netless_obstacle_count': sum(obj.net is None for obj in obstacles),
    })


def build(run_dir: Path, *, geometry_tolerance_dbu: float = 2.0):
    """从当前运行目录读取导出，返回既有八项板模型。

    顺序是 board、geometry、constraints、pre、vias、connections、copper、pin_by_id。
    内部几何与孔心使用源 DBU，审计中的面积使用 mm²；先核对尺度，再按四个构建步骤组装。
    run_dir 与 geometry_tolerance_dbu 由调用方显式传入；本函数会写当前目录的几何审计 JSON。"""
    run_dir = Path(run_dir).resolve()
    tolerance = float(geometry_tolerance_dbu)
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("geometry_tolerance_dbu must be finite and positive")
    (run_dir / "reports").mkdir(parents=True, exist_ok=True)

    geometry = load(run_dir / 'export_exact/pcb_geometry.json')
    native = load(run_dir / 'export_exact/native_copper.json')
    constraints = load(run_dir / 'export/pcb_constraints_p85.json')
    pre = load(run_dir / 'inputs/pre_assign_result.json')
    scale = float(geometry['export_meta']['dbu_per_user_unit'])
    assert (
        geometry['export_meta']['source_units'] == 'millimeters'
        and native['dbu_per_mm'] == scale
    )

    layers = etch_layers_from_geometry(geometry)
    keepins = geometry['keepin_route']
    if not isinstance(keepins, list):
        keepins = [keepins]
    boundary = unary_union([_shape_from_record(record, tolerance) for record in keepins])
    keepouts = _build_keepouts(geometry, layers, tolerance)
    obstacles, audits, copper, terminals, pin_by_id = _build_native_copper(
        geometry, native, scale, tolerance,
    )
    vias, connections = _collect_branch_objects(geometry, obstacles, tolerance)
    board = BoardGeometry(
        scale, layers, boundary, keepouts, obstacles, dict(terminals),
        Counter(obj['kind'] for obj in native['objects']), [], tolerance,
    )
    _write_native_geometry_audit(run_dir, native, audits, obstacles, tolerance)
    return board, geometry, constraints, pre, vias, connections, copper, pin_by_id

def main():
    import argparse
    parser = argparse.ArgumentParser(description="Build a board model with explicit inputs")
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--geometry-tolerance-dbu", type=float, default=2.0)
    args = parser.parse_args()
    board, _, _, _, vias, _, _, pins = build(args.run_dir, geometry_tolerance_dbu=args.geometry_tolerance_dbu)
    print(json.dumps({"layers": board.etch_layers, "area_mm2": board.boundary.area / board.dbu_per_mm**2,
                      "obstacles": len(board.obstacles), "vias_with_net": len(vias),
                      "pins": len(pins), "unknown": board.unknown_objects}))


if __name__ == "__main__":
    main()
