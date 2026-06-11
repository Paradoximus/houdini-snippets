# Polyline Bone Deformer

Деформер для густо ресемплированного полилайна, который ведёт себя как набор костей **без иерархии**: двигаешь точки в упрощённой (Unrefine) копии того же полилайна — исходный густой полилайн аккуратно следует за изменениями вдоль топологии, а не по proximity.

## Inputs

- **0** — dense polyline (густо ресемплированный)
- **1** — rest control (Unrefine от input 0 — оставлены только точки на сильных изгибах)
- **2** — deformed control (та же топология что input 1, точки сдвинуты)

## Parameter

На ноде завести spare-параметр **Vector** с именем `up` — нормаль плоскости трассы.
- XZ-плоскость (карты, top-down) → `0, 1, 0`
- XY-плоскость → `0, 0, 1`

## Подход

Две вещи, на которых легко споткнуться, и как они решены:

1. **Mismatch arclen.** Dense идёт по реальным закруглениям, control между угловыми точками **спрямлён**. Длина дуги у них разная, поэтому маппить по arclen — значит уводить точки около углов на чужой сегмент (на скрине это вылезает треугольными шипами). Решение: control — подмножество dense, значит каждый control-узел матчится со своим индексом на dense по позиции (forward scan, монотонно). Связь — по индексам, а не по длине.

2. **Frame flips на резких углах.** Parallel-transport бинормали нестабилен при поворотах близких к 180°. Вместо PT — простой фрейм от глобального `up`: `right = cross(tan, up_ref)`. Фрейм строится на каждом control-узле, внутри сегмента линейно блендится → C0-непрерывность на стыках, без изломов.

Параметр `t` внутри сегмента — доля dense-arclen между двумя соответствующими control-узлами. Offset точки от прямого rest-сегмента раскладывается в локальном фрейме и собирается на deformed-сегменте.

## Code (Detail Wrangle)

```vex
// 0: dense polyline
// 1: rest control (unrefine of 0)
// 2: deformed control (same topo as 1)

int n0 = npoints(0);
int n1 = npoints(1);

if (npoints(2) != n1) error("Input 1 and 2 must have same point count.");

// --- read controls ---
vector restP[]; resize(restP, n1);
vector defP[];  resize(defP,  n1);
for (int i = 0; i < n1; i++) {
    vector pr = point(1, "P", i);
    vector pd = point(2, "P", i);
    restP[i] = pr;
    defP[i]  = pd;
}

// --- dense arclen ---
float darc[]; resize(darc, n0);
darc[0] = 0;
vector prev = point(0, "P", 0);
for (int i = 1; i < n0; i++) {
    vector cur = point(0, "P", i);
    vector d = cur - prev;
    darc[i] = darc[i-1] + length(d);
    prev = cur;
}

// --- map each control node to its dense index by position (monotonic forward scan) ---
int denseIdx[]; resize(denseIdx, n1);
denseIdx[0] = 0;
int searchFrom = 1;
for (int i = 1; i < n1; i++) {
    vector target = restP[i];
    int best = searchFrom;
    float bestD = 1e18;
    for (int k = searchFrom; k < n0; k++) {
        vector dp = point(0, "P", k);
        vector diff = dp - target;
        float d = dot(diff, diff);
        if (d < bestD) {
            bestD = d;
            best = k;
            if (d < 1e-10) break;
        }
    }
    denseIdx[i] = best;
    searchFrom = best + 1;
}
denseIdx[n1-1] = n0 - 1;

// --- up reference (plane normal of the track) ---
vector up_ref = chv("up");
if (dot(up_ref, up_ref) < 1e-9) up_ref = set(0, 1, 0);

// --- per-node tangents (central diff) ---
vector tanR[]; resize(tanR, n1);
vector tanD[]; resize(tanD, n1);
for (int i = 0; i < n1; i++) {
    int a = max(i - 1, 0);
    int b = min(i + 1, n1 - 1);
    vector dR = restP[b] - restP[a];
    vector dD = defP[b]  - defP[a];
    tanR[i] = normalize(dR);
    tanD[i] = normalize(dD);
}

// --- per-node "right" vectors via up_ref (stable, no PT) ---
vector riR[]; resize(riR, n1);
vector riD[]; resize(riD, n1);
for (int i = 0; i < n1; i++) {
    vector cR = cross(tanR[i], up_ref);
    vector cD = cross(tanD[i], up_ref);
    riR[i] = normalize(cR);
    riD[i] = normalize(cD);
}

// --- deform dense by index-based segmentation ---
for (int p = 0; p < n0; p++) {
    int lo = 0, hi = n1 - 1;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        if (denseIdx[mid] <= p) lo = mid + 1; else hi = mid;
    }
    int seg = clamp(lo - 1, 0, n1 - 2);

    float dlen = darc[denseIdx[seg+1]] - darc[denseIdx[seg]];
    float t = dlen > 1e-9 ? (darc[p] - darc[denseIdx[seg]]) / dlen : 0.0;
    t = clamp(t, 0.0, 1.0);

    vector A  = restP[seg];
    vector B  = restP[seg + 1];
    vector A2 = defP[seg];
    vector B2 = defP[seg + 1];
    vector P  = point(0, "P", p);

    vector tR_raw = lerp(tanR[seg], tanR[seg+1], t);
    vector tR = normalize(tR_raw);
    vector rR_raw = lerp(riR[seg],  riR[seg+1],  t);
    vector rR_proj = rR_raw - dot(rR_raw, tR) * tR;
    vector rR = normalize(rR_proj);
    vector uR = cross(rR, tR);

    vector tD_raw = lerp(tanD[seg], tanD[seg+1], t);
    vector tD = normalize(tD_raw);
    vector rD_raw = lerp(riD[seg],  riD[seg+1],  t);
    vector rD_proj = rD_raw - dot(rD_raw, tD) * tD;
    vector rD = normalize(rD_proj);
    vector uD = cross(rD, tD);

    vector proj_rest = lerp(A, B, t);
    vector off = P - proj_rest;
    float oa = dot(off, tR);
    float os = dot(off, rR);
    float ov = dot(off, uR);

    vector proj_def = lerp(A2, B2, t);
    vector newP = proj_def + oa * tD + os * rD + ov * uD;

    setpointattrib(0, "P", p, newP, "set");
}
```

## Notes

- Inputs 1 и 2 должны иметь одинаковое число точек и одинаковый порядок.
- Точки в input 0 идут по порядку вдоль полилайна (после Resample это так).
- Если попадётся вырожденный угол ≈180° (U-turn), тангенс через центральную разность вырождается — проще руками сдвинуть промежуточную точку в Unrefine, чем городить ветвление в коде.
- Если нужна более гладкая сборка между сегментами — заменить `lerp(A, B, t)` на Catmull-Rom через 4 узла.
