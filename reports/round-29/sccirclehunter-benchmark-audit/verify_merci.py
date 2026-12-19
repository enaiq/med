"""Reconstruct the released MERCI count null and a synthetic tied-rank control."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import ceil, comb
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
import json
import re

SOURCE = json.loads(Path(__file__).with_name("merci-sources.json").read_text())


def get(name, source_dir):
    info = SOURCE["inputs"][name]
    if source_dir:
        raw = (source_dir / name).read_bytes()
    else:
        with urlopen(Request(info["url"], headers={"User-Agent":"scientific-statistical-audit/1.0"}), timeout=60) as f:
            raw = f.read()
    if sha256(raw).hexdigest() != info["sha256"]:
        raise ValueError(f"Frozen source changed: {name}")
    return raw


def tails(n, k, xs):
    den = comb(n,k)
    return [float(Fraction(sum(comb(k,j)*comb(n-k,k-j)
                               for j in range(max(x,0,2*k-n),k+1)),den)) for x in xs]


def main():
    p = ArgumentParser(); p.add_argument("--source-dir",type=Path)
    path = p.parse_args().source_dir
    scan = {k:get(k,path) for k in SOURCE["inputs"]}
    article=ET.fromstring(scan["article.xml"])
    node=next(x for x in article.iter("sec") if x.findtext("title")=="Mitochondrial transfer analysis")
    words=" ".join("".join(node.itertext()).split())
    assert "empirical P-value < 0.0001" in words
    assert "percent with the highest RCM value" in words
    cell=scan["merci_CellNumber_test.r"].decode()
    null=scan["merci_Random_perfs_test.r"].decode()
    rec=scan["merci_MERCI_ReceiverPre.r"].decode()
    b=int(re.search(r"Number_R=(\d+)\)\s*\{",cell).group(1))
    assert "sum(R.ns >= Ob.n)/length(R.ns)" in cell and "Ratio <- preN/maxN" in cell
    assert "p.adjust(p_value, method='BH')" in cell
    assert "top_ranks=seq(100, 10, by=-10)" in cell
    q="break_point <- ceiling(quantile(1:length("
    assert q+"R_rank1), cutoff))" in null and q+"rank1), cutoff))" in rec
    assert null.count("sample(1:pre_cellNum)") == 2
    assert 'Reduce(intersect, list(pa.list1, pa.list2))' in null and 'Reduce(intersect, list(pa.list1, pa.list2))' in rec
    assert "Donor_Vrank <- sort(rank1, decreasing=TRUE)" in rec and "Donor_MTrank <- sort(rank2, decreasing=TRUE)" in rec
    n=101
    k=ceil(1+Fraction(n-1,5))  # default R quantile type 7; 20% of ranks 1:n
    ids=list(range(n))
    high_a=set(ids[:6]); high_b=set(ids[-6:])
    top=lambda order,high: set(sorted(order,key=lambda idx: idx in high,reverse=True)[:k])
    same=len(top(ids,high_a) & top(ids,high_b))
    reversed_b=len(top(ids,high_a) & top(ids[::-1],high_b))
    assert (k,same,reversed_b,len(high_a & high_b)) == (21,15,0,0)
    assert tails(8,2,[0,1,2]) == [1.,13/28,1/28]  # exhaustive top-set control
    # Independent uniform tie resolution: permutations of tied low-score positions.
    # T_a fills k-6 from 95: j of those from B's 6 high scores, the rest from middles.
    # Given j, B's k-6 low selections sample from 95 with k-j in A's selected set.
    exact=Fraction(0,1)
    denom=comb(n-6,k-6)
    for j in range(7):
        prob_j=Fraction(comb(6,j)*comb(n-12,k-6-j),denom)
        # B's high six contribute j. Within B's 95 low cells, k-j are positives in A's set.
        z=sum(comb(k-j,t)*comb(n-6-(k-j),k-6-t) for t in
              range(max(0,same-j),min(k-j,k-6)+1))
        exact += prob_j * Fraction(z,denom)
    assert exact > 0
    j={"paper":{"entry":"Mitochondrial transfer analysis","printed_threshold":1e-4,
                "reported_search_percent_cuts":list(range(10,101,10))},
       "current_pinned_public_defaults":{"per_cutoff_B":b,"empirical_grid_first_nonzero":1/b,
          "raw_b_over_B_at_zero_exceedances":0.,"add_one_at_zero_exceedances":1/(b+1),
          "exact_binomial_one_sided_95_upper_at_zero":1-.05**(1/b),
          "first_B_for_strict_add_one_p_under_1e_4":10000},
       "if_B_is_10000":{"add_one_at_zero_exceedances":1/10001,
                        "exact_binomial_one_sided_95_upper_at_zero":1-.05**(1/10000)},
       "two_disjoint_high_score_sets_tie_fixture":{"n":n,"k":k,"above_tie_in_each":6,
          "overlap_above_tie":0,"released_stable_common_order_overlap":same,
          "released_stable_second_input_reversed_overlap":reversed_b,
          "uniform_independent_top_set_null_upper_tail_at_same":tails(n,k,[same])[0],
          "uniform_independent_top_set_null_upper_tail_at_reversed":tails(n,k,[reversed_b])[0],
          "independent_uniform_low_tie_resolution_upper_tail_for_overlap_15":float(exact),
          "uninformative_all_tied_stable_common_order_overlap":k,
          "uninformative_all_tied_exact_upper_tail_under_independent_unique_rank_null":tails(n,k,[k])[0]}}
    print(json.dumps(j,ensure_ascii=False,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
