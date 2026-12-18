"""Probe the static weak-field variation with a spatially varying M'(Z).

The extracted invariants are quadratic about common Minkowski space.  The
weight is left arbitrary: this is a diagnostic of the leading weak-field
variation, not a solution of the full nonlinear two-metric equations.
"""
import json
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_symbolic import quadratic_action


action = quadratic_action("scalar", trace_interaction=True, sq_interaction=True,
                          combined_argument=True)
sy = action.symbols
flat = {sy[name]: value for name, value in (("a", 1), ("b", 1), ("X", 1),
                                             ("U", 0), ("V", 0), ("W", 0))}
q, qt, qz = action.fields, action.time_derivatives, action.spatial_derivatives
qtz = tuple(sp.Symbol(f"{f}_tz", real=True) for f in q)
qtt = tuple(sp.Symbol(f"{f}_tt", real=True) for f in q)
qzz = tuple(sp.Symbol(f"{f}_zz", real=True) for f in q)
variables = q + qt + qz
first = dict(zip(map(str, q), qz, strict=True))
second = dict(zip(map(str, q), qzz, strict=True))
gp, gt, hp, ht = sp.symbols("ordinary_gradient twin_gradient ordinary_curvature twin_curvature", real=True)
static = dict.fromkeys(variables + qtt + qtz + qzz, 0)
for name, sign in (("phi", 1), ("zeta", -1), ("ell", -1)):
    static[first[name]], static[second[name]] = sign * gp, sign * hp
for name, sign in (("phihat", 1), ("zetahat", -1), ("ellhat", -1)):
    static[first[name]], static[second[name]] = sign * gt, sign * ht

result = {}
for name in ("trace_weight", "sq_weight"):
    extra = sp.expand(sy["a0bar"]**2 * sp.diff(action.Z2, sy[name]).subs(flat, simultaneous=True))
    point = sp.expand(extra.subs(static, simultaneous=True))
    if point != 0:
        raise ValueError(f"{name} does not vanish on the static ansatz: {point}")
    constant_residuals, spatial_momenta = {}, {}
    for field, temporal, spatial in zip(q, qt, qz, strict=True):
        pt, pz = sp.diff(extra, temporal), sp.diff(extra, spatial)
        dt = sum(sp.diff(pt, v)*speed for v, speed in zip(variables, qt+qtt+qtz, strict=True))
        dz = sum(sp.diff(pz, v)*speed for v, speed in zip(variables, qz+qtz+qzz, strict=True))
        constant_residuals[str(field)] = sp.expand((sp.diff(extra, field)-dt-dz).subs(static, simultaneous=True))
        spatial_momenta[str(field)] = sp.expand(pz.subs(static, simultaneous=True))
    projected = {}
    for label, suffix in (("ordinary", ""), ("twin", "hat")):
        projected[label] = sp.expand(spatial_momenta["phi"+suffix]
                                     -spatial_momenta["zeta"+suffix]
                                     -spatial_momenta["ell"+suffix])
    result[name] = {"pointwise_invariant": str(point),
                    "constant_weight_residuals": {k: str(v) for k,v in constant_residuals.items() if v != 0},
                    "spatial_momenta": {k: str(v) for k,v in spatial_momenta.items() if v != 0},
                    "projected_spatial_momenta": {k: str(v) for k,v in projected.items()}}

base = sp.expand(action.Z2.subs(flat, simultaneous=True).subs(
    {sy["trace_weight"]: 0, sy["sq_weight"]: 0}, simultaneous=True).subs(static, simultaneous=True))
result["base_static_Z2"] = str(base)
result["base_static_dZ2_dz"] = str(sp.expand(sp.diff(base, gp)*hp + sp.diff(base, gt)*ht))

# Independently vary all 10 components of a static 3-D metric before
# imposing the single-potential background.  The perturbation derivatives
# represent the *relative* metric; the ordinary and twin equations receive
# opposite connection variations at this order.  Diagonal Minkowski metrics
# make the contractions explicit rather than reusing the 1-D generator.
eta = (-1, 1, 1, 1)
p = (sp.S.Zero, *sp.symbols("p1:4", real=True))
dh = {(d, i, j): sp.Symbol(f"dh{d}_{i}{j}", real=True)
      for d in range(1, 4) for i in range(4) for j in range(i, 4)}
def grad(d, i, j):
    return sp.S.Zero if d == 0 else dh[d, min(i, j), max(i, j)]
def base_grad(d, i, j):
    return -2*p[d] if i == j else sp.S.Zero
def conn(gradient, a, b, c):
    return eta[a]*(gradient(b, a, c)+gradient(c, a, b)-gradient(a, b, c))/2
base_c = {(a,b,c): conn(base_grad,a,b,c) for a in range(4) for b in range(4) for c in range(4)}
delta_c = {(a,b,c): conn(grad,a,b,c) for a in range(4) for b in range(4) for c in range(4)}
def c(a,b,c): return base_c[a,b,c]
def d(a,b,c): return delta_c[a,b,c]
B = [sum(eta[m]*c(a,m,m) for m in range(4)) for a in range(4)]
dB = [sum(eta[m]*d(a,m,m) for m in range(4)) for a in range(4)]
L = [sum(c(k,a,k) for k in range(4)) for a in range(4)]
dL = [sum(d(k,a,k) for k in range(4)) for a in range(4)]
delta_upsilon = sum(eta[m]*(d(a,m,n)*c(n,m,a)+c(a,m,n)*d(n,m,a)
                    -d(a,m,m)*L[a]-c(a,m,m)*dL[a])
                    for m in range(4) for a in range(4) for n in range(4))
# The trace terms in the previous expression carry no n index.
delta_upsilon += 3*sum(eta[m]*(d(a,m,m)*L[a]+c(a,m,m)*dL[a])
                       for m in range(4) for a in range(4))
delta_s2 = sum(dB[a]*L[a]+B[a]*dL[a] for a in range(4))
delta_s3 = 2*sum(eta[a]*B[a]*dB[a] for a in range(4))
delta_s4 = 2*sum(eta[a]*L[a]*dL[a] for a in range(4))
delta_s5 = 2*sum(eta[a]*eta[b]*eta[k]*c(a,b,k)*d(a,b,k)
                 for a in range(4) for b in range(4) for k in range(4))
delta_sq = sp.expand((3*delta_upsilon+delta_s2-delta_s3-delta_s4+delta_s5)/2)
delta_trace = sp.expand(delta_s3)
result["independent_static_3d"] = {
    "independent_metric_spatial_derivatives": len(dh),
    "sq_first_variation": str(delta_sq),
    "trace_first_variation": str(delta_trace),
    "interpretation": "All spatial metric derivatives are varied before the static background is imposed."}
if delta_sq != 0 or delta_trace != 0:
    raise ValueError("An added invariant has a nonzero independent 3-D static first variation")
result["interpretation"] = ("For weight w(z)=M'(Z(z)), the extra Euler-Lagrange term is "
                            "-w_z times each spatial momentum, in addition to w times the "
                            "constant-weight residual. The projected momenta correspond only to "
                            "variations within the static ansatz. A full relativistic nonlinear "
                            "solution and physical force law require further analysis.")
Path("variable_weight.json").write_text(json.dumps(result, indent=2)+"\n")
print(json.dumps(result, indent=2), flush=True)
