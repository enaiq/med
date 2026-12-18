#!/usr/bin/env python3
"""Replicate the 2023 MoCA-BC forest panel and its six-row random-effects estimates.

Dependencies: numpy, scipy. A fitted univariate model matching the original
figure is used for the conditional comparison. No participant-level records.
"""
import json
from fractions import Fraction
from pathlib import Path

from numpy import array, einsum, exp, eye, log, logaddexp, sqrt, stack, sum
from numpy.linalg import inv
from numpy.polynomial.hermite import hermgauss
from scipy.optimize import minimize
from scipy.special import expit, logit, logsumexp
from scipy.stats import beta, norm

DATA=json.loads(Path(__file__).with_name("forest-cells.json").read_text(encoding="utf-8"))


def cp(k,n):
    return [float(beta.ppf(.025,k,n-k+1)) if k else 0.0,
            float(beta.ppf(.975,k+1,n-k)) if k<n else 1.0]


def list_round(a, d=6):
    return [round(float(v), d) for v in a]


def figure_count(n, printed):
    k=[k for k in range(n+1) if abs(Fraction(k,n)-Fraction(str(printed[0])))<=Fraction(1,2000)]
    assert len(k)==1
    assert list_round(cp(k[0],n),3)==printed[1:]
    return k[0]


def glmm(allocations):
    """Logit-normal model using Gauss-Hermite integration and analytic derivatives."""
    x,n=array(allocations, dtype=float).T
    gh, w=hermgauss(96)
    logw=log(w)
    x,n=x[:, None],n[:, None]

    def calc(theta):
        mu,logsigma=theta
        a=sqrt(2.0)*exp(logsigma)*gh
        z=mu+a
        p=expit(z)
        ll=-x*logaddexp(0,-z)-(n-x)*logaddexp(0,z)+logw
        c=logsumexp(ll,axis=1,keepdims=True)
        pr=exp(ll-c)
        U=x-n*p
        J=stack([U,U*a],axis=-1)
        score=einsum("ij,ijk->ik",pr,J)
        # E(H) + Cov(score at quadrature node) for integrated log likelihood.
        b=-n*p*(1-p)
        H0=stack([b+0*U,b*a+0*U,b*a+0*U,b*a*a+U*a],axis=-1).reshape(J.shape[:2]+(2,2))
        h=einsum("ij,ijkl->kl",pr,H0)
        h+=einsum("ij,ijk,ijl->kl",pr,J,J)-einsum("ij,ik->jk",score,score)
        return -float(sum(c)), -sum(score,axis=0), -h

    r=minimize(lambda t: calc(t)[0], array([logit(float(sum(x)/sum(n))),-0.8]), 
               jac=lambda t: calc(t)[1], hess=lambda t:calc(t)[2],
               method="trust-exact",options={"gtol":1e-9})
    f,g,H=calc(r.x)
    assert max(abs(g))<1e-6
    mu,logsigma=r.x
    se=sqrt(inv(H)[0,0])
    q=norm.ppf(.975)
    return {
        "rate_ci":list_round(expit(array([mu,mu-q*se,mu+q*se]))),
        "tau2":round(float(exp(2*logsigma)),6),
    }


def run():
    ret={}
    for estimand in DATA["estimands"]:
        printed=[]
        consistent=[]
        table=[]
        for row in DATA["figure_rows"]:
            n=row[f"{estimand}_n"]
            k=figure_count(n,row[f"{estimand}_rate_ci"])
            original=(k,n)
            revised=DATA["huang_2018_s3_rate_reconstruction"][row["education"]][estimand] if row["study"]=="Huang 2018" else original
            printed.append(original)
            consistent.append(revised)
            k2,n2=revised
            table.append({
                "study":row["study"],"education":row["education"],
                "forest_figure_count":original,"forest_figure_rounding_check":row[f"{estimand}_rate_ci"],
                "reconstructed_or_unchanged_count":[k2,n2],
                "reconstructed_or_unchanged_rate_ci":list_round([k2/n2,*cp(k2,n2)]),
            })
        pub=glmm(printed)
        source=DATA["figure_pooled"][estimand]
        assert list_round(pub["rate_ci"],3)==source["rate_ci"]
        assert round(pub["tau2"],4)==source["tau2"]
        alt=glmm(consistent)
        ret[estimand]={"rows":table,"reproduced_pooled":pub,"conditional_recomputed_pooled":alt}
    print(json.dumps(ret,indent=2,ensure_ascii=False))

run()
