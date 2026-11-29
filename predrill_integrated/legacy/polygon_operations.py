"""Pure upstream corridor geometry, extracted from commit 965e574. No I/O."""

from __future__ import annotations

import math

from typing import Optional

from shapely.geometry import Polygon, MultiPolygon

from shapely.ops import unary_union

CorridorList = list[tuple[float, Polygon]]

CorridorDict = dict[str, CorridorList]

def _to_poly(coords: list[list[float]]) -> Polygon:
    """将坐标列表转为 Shapely Polygon。"""
    return Polygon([(c[0], c[1]) for c in coords])

def get_rings(geom) -> list[list[tuple[float, float]]]:
    """从 Polygon / MultiPolygon 提取所有外轮廓坐标列表。"""
    if geom is None or geom.is_empty:
        return []
    if geom.geom_type == "Polygon":
        return [list(geom.exterior.coords)]
    if geom.geom_type == "MultiPolygon":
        return [list(g.exterior.coords) for g in geom.geoms]
    return []

def build_feasible_poly(
    board_poly: Polygon,
    obs_polys: list[Polygon],
) -> Polygon:
    """
    计算单层可行域 = 板框多边形 - 所有障碍物禁区的并集。

    Parameters
    ----------
    board_poly : Shapely Polygon
        板框多边形。
    obs_polys : list[Polygon]
        该层所有障碍物禁区多边形（forbidden_zone，已含 clearance）。

    Returns
    -------
    Polygon
        可行域多边形（可能是 MultiPolygon，但通常为 Polygon）。
    """
    if not obs_polys:
        return board_poly
    obs_union = unary_union(obs_polys)
    return board_poly.difference(obs_union)

def build_corridors(
    board_coords: list,
    obstacles_by_layer: dict[str, list],
    *,
    layers: Optional[list[str]] = None,
    line_width: float = 0.075,
    clearance: float = 0.075,
    n_max: int = 40,
    min_area: float = 0.5,
) -> CorridorDict:
    """
    对每一层计算板框等距偏置导流管。

    参数
    ----
    board_coords : list of [x, y]
        板框顶点坐标列表（已闭合或未闭合均可）。
    obstacles_by_layer : dict
        {layer_name: [forbidden_zone_coords_list, ...]}
        每层的障碍物禁区坐标列表，其中坐标为 [[x,y], ...] 格式。
    layers : list[str], optional
        要处理的层名列表，默认 ["TOP", "ART02", "ART03", "BOTTOM"]。
    line_width : float
        走线线宽（mm），默认 0.075mm。
    clearance : float
        安全间距（mm），默认 0.075mm。
        first_d = clearance + line_width / 2（第一条导流管离可行域边界的距离）
        pitch   = line_width + clearance（相邻导流管中心间距）
    n_max : int
        每层最多生成的导流管条数，默认 40。
    min_area : float
        偏移后多边形面积阈值（mm²），小于此值则停止生成，默认 0.5。

    返回
    ----
    CorridorDict
        {layer_name: [(d_mm, shapely_poly), ...]}
        d=0 对应可行域本身（用于填充色带），d>0 对应实际导流管。
    """
    if layers is None:
        layers = ["TOP", "ART02", "ART03", "BOTTOM"]

    board_poly = Polygon([(c[0], c[1]) for c in board_coords])

    # 物理参数
    half_buf = clearance + line_width / 2   # 首条导流管偏移量
    pitch    = line_width + clearance       # 相邻导流管间步距

    result: CorridorDict = {}

    for layer in layers:
        # 构建可行域
        obs_polys = [
            _to_poly(coords)
            for coords in obstacles_by_layer.get(layer, [])
        ]
        feasible = build_feasible_poly(board_poly, obs_polys)

        # 第 0 条 = 可行域本身（用于色带渲染，不是实际走线管道）
        curves: CorridorList = [(0.0, feasible)]

        for i in range(n_max):
            d = half_buf + i * pitch
            inner = feasible.buffer(-d, join_style=2)   # join_style=2=flat
            if inner.is_empty or inner.area < min_area:
                break
            curves.append((d, inner))

        result[layer] = curves

    return result

def walk_corridor_ring(
    start_pt: tuple[float, float],
    end_pt:   tuple[float, float],
    corr_geom,
) -> tuple[list[tuple[float, float]], tuple[float, float], tuple[float, float]]:
    """
    沿 corr_geom 的主外轮廓从 start_pt 附近走到 end_pt 附近。

    弧方向选择规则：
      优先选"弧中点 X 值夹在 start/end 之间"的一侧
      ─ 即沿板子长轴方向走，而不是绕远。
      若两侧均满足或均不满足，取较短（Euclidean 总长）的弧。

    返回
    ────
    (path_pts, start_proj, end_proj)
      path_pts   - [(x,y),...] 沿环的折线点（含端点投影）
      start_proj - ring 上最近于 start_pt 的顶点
      end_proj   - ring 上最近于 end_pt 的顶点
    """
    rings = get_rings(corr_geom)
    ring  = max(rings, key=len)   # 取最长的主外轮廓（主通道环）
    n     = len(ring) - 1         # 闭合环共 n 个不重复顶点

    # ── 线段投影：把 pt 投影到 ring 最近的线段上 ──────────────────
    # （旧版用"最近顶点"，会在顶点稀疏区域产生 60+mm 对角线，越出板框）
    def seg_proj(pt):
        best_d, best_i, best_p = 1e9, 0, ring[0]
        for i in range(n):
            x0, y0 = ring[i]; x1, y1 = ring[(i+1) % n]
            dx, dy  = x1 - x0, y1 - y0
            L2 = dx*dx + dy*dy
            if L2 < 1e-18: continue
            t  = max(0.0, min(1.0,
                     ((pt[0]-x0)*dx + (pt[1]-y0)*dy) / L2))
            px, py = x0+t*dx, y0+t*dy
            d = math.hypot(px-pt[0], py-pt[1])
            if d < best_d:
                best_d = d; best_i = i; best_p = (px, py)
        return best_i, best_p

    si, s_proj = seg_proj(start_pt)
    ei, e_proj = seg_proj(end_pt)

    # ── 正向弧：s_proj → ring[si+1] → ... → ring[ei] → e_proj ───
    def fwd_arc():
        path = [s_proj]
        idx  = (si + 1) % n
        for _ in range(n + 2):
            if idx == (ei + 1) % n:
                break
            path.append(ring[idx]); idx = (idx + 1) % n
        path.append(e_proj)
        return path

    # ── 反向弧：s_proj → ring[si] → ring[si-1] → ... → e_proj ───
    def bwd_arc():
        path = [s_proj]
        idx  = si
        for _ in range(n + 2):
            path.append(ring[idx])
            if idx == (ei + 1) % n:
                break
            idx = (idx - 1) % n
        path.append(e_proj)
        return path

    def arc_len(pts):
        return sum(math.hypot(pts[k+1][0]-pts[k][0], pts[k+1][1]-pts[k][1])
                   for k in range(len(pts)-1))

    fwd = fwd_arc()
    bwd = bwd_arc()

    x_lo = min(start_pt[0], end_pt[0]) - 12.0
    x_hi = max(start_pt[0], end_pt[0]) + 12.0

    def mid_x_ok(path):
        return x_lo <= path[len(path)//2][0] <= x_hi

    fwd_ok = mid_x_ok(fwd)
    bwd_ok = mid_x_ok(bwd)

    if fwd_ok and not bwd_ok:
        path = fwd
    elif bwd_ok and not fwd_ok:
        path = bwd
    else:
        path = fwd if arc_len(fwd) <= arc_len(bwd) else bwd

    return path, s_proj, e_proj
