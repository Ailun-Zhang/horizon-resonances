"""Check delivered exact results, conventions, normalization, and source hashes."""
from pathlib import Path
import json, hashlib
import sympy as sp

ROOT=Path(__file__).resolve().parent
checks=[]
def read(name):
    return json.loads((ROOT/name).read_text(encoding="utf-8"))
def check(name, value):
    assert bool(value), name
    checks.append({"name":name,"passed":True})

for n in (2,3):
    rec=read(f"aligned_n{n}_checks.json")
    check(f"aligned n={n} all coefficients",rec["Q2_residual"]==0 and
          all(rec[k]==[] for k in ["gradient_coefficients_nonzero",
              "Hessian_coefficients_nonzero","full_covariant_cubic_coefficients_nonzero"]))
    check(f"aligned n={n} full component count",
          rec["independent_symmetric_cubic_components"]==sp.binomial(2*n+2,3))

for name,keys in [
    ("zero_wolfram_results.json",["linear","quadratic","cubic","quarticResidual"]),
    ("zero_invariant_results.json",["rawResidual","reducedResidual"]),
    ("zero_n3_results.json",["residual"]),
    ("zero_n3_fourth_results.json",["residual","mixed_fast_null_coefficient"]),
    ("zero_fourth_results.json",["T4_E2_E2_E0_E0_coordinate_basis",
                                "ordered_nabla_e_nabla_z_nabla_z_dV_e"])]:
    rec=read(name)
    check(name,all(rec[k]=="0" for k in keys))

r=read("beyond_counterexample.json")
S=sp.sympify
H=sp.Matrix([[S(v) for v in row] for row in r["H"]])
G=sp.diag(*map(S,r["G_diagonal"]))
U=sp.Matrix([[S(v) for v in row] for row in r["slow_unit_basis"]])
w=sp.Matrix(list(map(S,r["fast_unit_vector"])))
Q2=S(r["Q2"])
zero_matrix=lambda a: all(sp.simplify(x)==0 for x in a)
check("counterexample exact gradient",all(S(x)==0 for x in r["gradient"]))
check("counterexample G self-adjoint H",zero_matrix(G*H-H.T*G))
check("counterexample normalized E1",zero_matrix(U.T*G*U-sp.eye(2)) and zero_matrix(H*U-2*U))
check("counterexample normalized E2",sp.simplify((w.T*G*w)[0]-1)==0 and zero_matrix(H*w-6*w))
h=list(map(S,r["h_exact"]))
lam=sp.symbols("lam")
check("counterexample full spectrum",sp.simplify(H.charpoly(lam).as_expr()-sp.prod(lam-v for v in h))==0)
check("counterexample exact positive spectrum",all(sp.ask(sp.Q.positive(v)) is True for v in h))
gamma=(9-sp.sqrt(33))/15
cov=S(r["covariant_T_y2_x3_x3"])
check("counterexample normalized nonzero Gamma",sp.simplify(2*sp.sqrt(2)*cov/(20*Q2)-gamma)==0)
check("counterexample raw and connection",sp.simplify(S(r["ordinary_T_y2_x3_x3"])-
      S(r["connection_subtraction_T_y2_x3_x3"])-cov)==0)

r=read("beyond_alpha_and_jet.json")
u,v,beta=sp.symbols("u v beta",real=True)
local={"u":u,"v":v,"beta":beta}
check("alpha fast derivative",sp.factor(S(r["alpha_constant"]["hfast_derivative"],locals=local)+
      15*(3*u*u+v*v)/(2*(u*u+v*v)))==0)
j=r["general_prepotential_fifth_jet"]
check("fifth-jet exact Gamma",sp.simplify(S(j["Gamma"],locals=local)+beta/(30*sp.sqrt(3)))==0)
check("fifth-jet lower jets unchanged",j["C"]=="3/4" and j["DC"]=="0")
a=read("beyond_alpha_tuned.json")
A=sp.Matrix([[S(v) for v in row] for row in a["matrix_A"]])
b=sp.Matrix(list(map(S,a["epsilon_forcing"])))
ell=sp.Matrix([list(map(S,a["obstruction_left_vectors"][0]))])
check("alpha tuned exact obstruction",zero_matrix(ell*A) and
      sp.simplify((ell*b)[0]-(32+10*sp.sqrt(33))/3)==0)

for stem in ["TT0511117","NTT07054554"]:
    p=ROOT/"zero_sources"/(stem+".pdf")
    r=read("zero_sources/"+stem+"_preflight.json")
    if p.exists():
        check(stem+" source binding",hashlib.sha256(p.read_bytes()).hexdigest()==r["sha256"])
    else:
        print("skip "+stem+" source binding: zero_sources/"+stem+".pdf (arXiv) not redistributed; expected SHA-256 "+r["sha256"])
    check(stem+" structural preflight",r["verdict"]=="PASS")

for name in ["PROOF.md","REPORT.md","ZERO_MODES.md","BEYOND.md"]:
    text=(ROOT/name).read_text(encoding="utf-8")
    check(name+" math delimiters",text.count(r"\(")==text.count(r"\)") and
          text.count(r"\[")==text.count(r"\]"))
report=(ROOT/"REPORT.md").read_text(encoding="utf-8")
check("report concise",len(report.split())<1600)
result={"status":"PASS","checks":checks,"count":len(checks),
        "zero_policy":"All mathematical zero checks exact; decimals only display algebraic numbers.",
        "scope":"Artifact and convention integration checks; not an additional proof or exhaustive search."}
(ROOT/"QA.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
print(json.dumps({"status":"PASS","checks":len(checks)},indent=2))
