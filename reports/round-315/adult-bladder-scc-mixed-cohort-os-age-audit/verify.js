"use strict";
// Aggregate print fields: Liu et al., TAU 2020 DOI 10.21037/tau.2020.02.12.
const n = 67;
const histology = [19, 48];
const full = [38, 67, 567];
const split = [[[22, 41, 537], [7, 26, 269]],
               [[19, 37, 514], [10, 30, 333]]];
const roundAtTenth = (a, b) => Math.floor((2000*a+b)/(2*b));
const pct = (a,b) => 100*a/b;
const check = (b, name) => { if (!b) throw new Error(name); };
const summarize = g => {
  const numerator=g.reduce((acc,row)=>acc+row[0],0);
  const denominator=g.reduce((acc,row)=>acc+row[1],0);
  check(denominator===n,"partition covers cited total");
  check(g.every(row=>roundAtTenth(row[0],row[1])===row[2]),"printed subgroup percentage");
  return {numerator,denominator,percent:pct(numerator,denominator),
    rows:g.map(([a,b,q])=>({numerator:a,denominator:b,printed_percent:q/10,computed_percent:pct(a,b)}))};
};
check(full[1]===n && roundAtTenth(full[0],full[1])===full[2],"overall percent check");
check(histology[0]+histology[1]===n,"histology accounts for total");
const a=summarize(split[0]), b=summarize(split[1]);
check(a.numerator===29 && b.numerator===29,"two partition numerators");
const hundredthsProse=6740,hundredthsTable=6800;
const gap=(hundredthsTable-5)-(hundredthsProse+5);
check(gap===50,"published age display intervals");
const out={histology:{pure:histology[0],mixed:histology[1],pooled:n},
  os_printed:{numerator:full[0],denominator:n,printed_percent:full[2]/10,computed_percent:pct(full[0],n)},
  unweighted_partition_replays:[a,b],
  numerator_difference:full[0]-a.numerator,
  percentage_point_difference:pct(full[0]-a.numerator,n),
  ages:{abstract_median:hundredthsProse/100,body_median:hundredthsProse/100,
    table_median:hundredthsTable/100,table_range:[42,88],
    display_intervals:[[ (hundredthsProse-5)/100,(hundredthsProse+5)/100 ],
      [ (hundredthsTable-5)/100,(hundredthsTable+5)/100 ]],
    displayed_difference_years:(hundredthsTable-hundredthsProse)/100,minimum_gap_years:gap/100}};
console.log(JSON.stringify(out,null,2));
