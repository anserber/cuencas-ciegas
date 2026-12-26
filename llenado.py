"""Llenado, rebose y unión de cubetas en un modelo de terreno. Cascada de llenado con lluvia uniforme."""
import heapq
import numpy as np
from numba import njit

@njit(cache=True)
def etiquetar(z, ok, orden):
    """Punto bajo al que drena cada celda (0 = fuera del vuelo)."""
    H, W = z.shape; lab = np.full(z.size, -1, np.int32); n = 1; zf = z.ravel(); okf = ok.ravel(); fondo = [-1]
    for q in orden:
        f, c = q // W, q % W; mejor = 0.0; dest = -2; igual = -2
        for a in range(-1, 2):
            for b in range(-1, 2):
                if a == 0 and b == 0: continue
                i, j = f + a, c + b
                if i < 0 or j < 0 or i >= H or j >= W or not okf[i * W + j]: dest = -9; continue
                k = i * W + j; s = (zf[q] - zf[k]) / (1.4142135623730951 if a and b else 1.0)
                if dest != -9:
                    if s > mejor: mejor = s; dest = k
                    elif s == 0 and lab[k] >= 0: igual = k
        if dest == -9: lab[q] = 0
        elif dest >= 0: lab[q] = lab[dest]
        elif igual >= 0: lab[q] = lab[igual]
        else: lab[q] = n; n += 1; fondo.append(q)
    return lab, n

@njit(cache=True)
def bordes(z, ok, lab):
    H, W = z.shape; A = []; B = []; E = []; zf = z.ravel()
    for f in range(H):
        for c in range(W):
            q = f * W + c
            if lab[q] < 0: continue
            for a, b in ((0, 1), (1, 0), (1, 1), (1, -1)):
                i, j = f + a, c + b
                if i >= H or j < 0 or j >= W: continue
                k = i * W + j
                if lab[k] < 0 or lab[k] == lab[q]: continue
                A.append(lab[q]); B.append(lab[k]); E.append(max(zf[q], zf[k]))
    return np.array(A), np.array(B), np.array(E)

@njit(cache=True)
def raiz(u, x):
    while u[x] != x: u[x] = u[u[x]]; x = u[x]
    return x

@njit(cache=True)
def jerarquia(n, A, B, E, orden):
    """Árbol de cubetas: padre, hijos, cota de rebose y punto bajo que recibe el exceso."""
    M = 2 * n; padre = np.full(M, -1, np.int64); h1 = np.full(M, -1, np.int64); h2 = np.full(M, -1, np.int64)
    cota = np.full(M, np.inf); a_donde = np.zeros(M, np.int64); u = np.arange(M); nodo = np.arange(M); m = n
    for t in orden:
        a, b = raiz(u, A[t]), raiz(u, B[t])
        if a == b: continue
        fa, fb = raiz(u, 0) == a, raiz(u, 0) == b; na, nb = nodo[a], nodo[b]
        if fa or fb:                                    # una de las dos ya sale del vuelo
            x, dest = (nb, A[t]) if fa else (na, B[t]); cota[x] = E[t]; a_donde[x] = dest; u[a] = b; nodo[b] = 0
        else:
            cota[na] = E[t]; a_donde[na] = B[t]; cota[nb] = E[t]; a_donde[nb] = A[t]
            padre[na] = m; padre[nb] = m; h1[m] = na; h2[m] = nb; u[a] = b; nodo[b] = m; m += 1
    return m, padre[:m], h1[:m], h2[:m], cota[:m], a_donde[:m]

@njit(cache=True)
def asignar(zf, lab, padre, cota):
    """Cubeta más pequeña que cubre cada celda al llenarse (-1 si nunca se cubre)."""
    r = np.full(lab.size, -1, np.int32)
    for q in range(lab.size):
        x = lab[q]
        if x <= 0: continue
        while x != -1 and not (cota[x] > zf[q]): x = padre[x]
        r[q] = x
    return r

@njit(cache=True)
def simular(m, n, padre, h1, h2, vol, a_donde, area, tope):
    """Lluvia creciente, en metros. Devuelve inicio y fin de llenado de cada nodo y la historia de caudales."""
    act = np.arange(m); tasa = np.zeros(m); w = np.zeros(m); t0 = np.zeros(m); llena = np.zeros(m, np.bool_)
    ini = np.full(m, np.inf); fin = np.full(m, np.inf); ver = np.zeros(m, np.int64); ev = [(0.0, 0, 0)]; ev.pop()
    HT = [0.0]; HN = [0]; HW = [0.0]; HR = [area[0]]; sale = 0.0; ts = area[0]; tu = 0.0
    for i in range(1, n):
        tasa[i] = area[i]; ini[i] = 0.0; heapq.heappush(ev, (vol[i] / area[i], i, 0)); HT.append(0.0); HN.append(i); HW.append(0.0); HR.append(area[i])
    while ev:
        t, x, v = heapq.heappop(ev)
        if v != ver[x] or llena[x]: continue
        if t > tope: break
        llena[x] = True; fin[x] = t; w[x] = vol[x]; HT.append(t); HN.append(x); HW.append(vol[x]); HR.append(0.0); p = padre[x]
        if p != -1:
            s = h1[p] if h2[p] == x else h2[p]
            if llena[s]:                                # las dos llenas: se unen
                act[x] = p; act[s] = p; w[p] = vol[x] + vol[s]; tasa[p] = tasa[x]; t0[p] = t; ini[p] = t; ver[p] += 1
                HT.append(t); HN.append(p); HW.append(w[p]); HR.append(tasa[p]); heapq.heappush(ev, (t + max(vol[p] - w[p], 0.0) / tasa[p], p, ver[p])); continue
        d = x; r = tasa[x]
        while True:                                     # el exceso baja hasta una cubeta con espacio
            l = a_donde[d]
            if l == 0: sale += ts * (t - tu); tu = t; ts += r; HT.append(t); HN.append(0); HW.append(sale); HR.append(ts); break
            d = l
            while act[d] != d: act[d] = act[act[d]]; d = act[d]
            if not llena[d]:
                w[d] += tasa[d] * (t - t0[d]); t0[d] = t; tasa[d] += r; ver[d] += 1
                HT.append(t); HN.append(d); HW.append(w[d]); HR.append(tasa[d]); heapq.heappush(ev, (t + max(vol[d] - w[d], 0.0) / tasa[d], d, ver[d])); break
            tasa[d] += r                                # llena, pero su caudal cuenta si luego se une
    return ini, fin, np.array(HT), np.array(HN), np.array(HW), np.array(HR)

@njit(cache=True)
def niveles(P, n, m, padre, h1, h2, ini, fin, wP, pos, tam, zs, cota, ca):
    """Cota del agua en cada nodo para una lluvia P (−inf si está seca)."""
    niv = np.full(m, -np.inf)
    for x in range(m - 1, 0, -1):
        p = padre[x]
        if p != -1 and niv[p] > -np.inf: niv[x] = niv[p]; continue
        if ini[x] > P or (x >= n and not ini[x] <= P): continue
        if fin[x] <= P: niv[x] = cota[x]; continue
        a, b = pos[x], pos[x] + tam[x]; lo = np.inf
        for k in range(a, b): lo = min(lo, zs[k])
        hi = cota[x]
        for _ in range(30):
            mid = (lo + hi) / 2; s = 0.0
            for k in range(a, b):
                if zs[k] < mid: s += mid - zs[k]
            if s * ca > wP[x]: hi = mid
            else: lo = mid
        niv[x] = (lo + hi) / 2
    return niv

class Llenado:
    def __init__(s, z, ok, dx, esc=None):
        s.z, s.ok, s.ca = z.astype(float), ok, dx * dx; zf = s.z.ravel(); q = np.flatnonzero(ok.ravel())
        s.lab, s.n = etiquetar(s.z, ok, q[np.argsort(zf[q], kind="stable")]); A, B, E = bordes(s.z, ok, s.lab)
        s.m, s.padre, s.h1, s.h2, s.cota, s.ad = jerarquia(s.n, A, B, E, np.argsort(E, kind="stable"))
        s.nodo = asignar(zf, s.lab, s.padre, s.cota); peso = ok.ravel().astype(float) if esc is None else np.where(ok, esc, 0).ravel()
        s.area = np.bincount(s.lab[q], peso[q], s.n) * s.ca; s.area[1:] = np.maximum(s.area[1:], 1e-6)
        r = np.flatnonzero(s.nodo >= 0); cnt = np.bincount(s.nodo[r], minlength=s.m).astype(float); sz = np.bincount(s.nodo[r], zf[r], s.m)
        for x in range(s.n, s.m): cnt[x] += cnt[s.h1[x]] + cnt[s.h2[x]]; sz[x] += sz[s.h1[x]] + sz[s.h2[x]]
        c = np.where(np.isfinite(s.cota), s.cota, 0); s.vol = np.maximum((cnt * c - sz) * s.ca, 0); s.vol[0] = 0
        s.tam = cnt.astype(np.int64); s.pos = np.zeros(s.m, np.int64); prop = np.bincount(s.nodo[r], minlength=s.m); k = 0
        for x in range(s.m - 1, -1, -1):                # cada nodo ocupa un tramo seguido: propias, hijo 1, hijo 2
            if s.padre[x] == -1: s.pos[x] = k; k += s.tam[x]
            if s.h1[x] != -1: s.pos[s.h1[x]] = s.pos[x] + prop[x]; s.pos[s.h2[x]] = s.pos[s.h1[x]] + s.tam[s.h1[x]]
        ord_n = np.argsort(s.nodo[r], kind="stable"); nn = s.nodo[r][ord_n]; dest = s.pos[nn] + np.arange(len(nn)) - np.searchsorted(nn, nn)
        s.zs = np.empty(len(r)); s.zs[dest] = zf[r][ord_n]
    def llover(s, tope=2.0):
        s.ini, s.fin, HT, HN, HW, HR = simular(s.m, s.n, s.padre, s.h1, s.h2, s.vol, s.ad, s.area, tope); s.H = HT, HN, HW, HR; return s
    def agua(s, P):
        """Volumen en cada nodo activo y profundidad del agua para P metros de escorrentía."""
        HT, HN, HW, HR = s.H; k = HT <= P; w = np.zeros(s.m); t = np.zeros(s.m); r = np.zeros(s.m); w[HN[k]] = HW[k]; t[HN[k]] = HT[k]; r[HN[k]] = HR[k]
        total = w + r * (P - t); s.sale = total[0]; s.wP = np.minimum(total, s.vol); niv = niveles(P, s.n, s.m, s.padre, s.h1, s.h2, s.ini, s.fin, s.wP, s.pos, s.tam, s.zs, s.cota, s.ca)
        v = np.where(s.lab > 0, niv[np.maximum(s.lab, 0)], -np.inf); return np.maximum(v - s.z.ravel(), 0).reshape(s.z.shape)
