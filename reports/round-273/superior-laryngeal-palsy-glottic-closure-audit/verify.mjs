// R273: all inputs are printed group aggregates from sources.json.
const sum = a => a.reduce((s,x)=>s+x,0);
const unilateral = { n: 163, movement: [0,20,143], closure: [16,147] };
const nEach = [12,118,33];
const byNerve = [[0,6,6,0,12],[0,11,107,10,108],[0,3,30,5,28]];
const columns = byNerve[0].map((_,i)=>sum(byNerve.map(r=>r[i])));
const subtotal = { n: sum(nEach), movement: columns.slice(0,3), closure: columns.slice(3) };
const closedDelta = subtotal.closure.map((v,i)=>v-unilateral.closure[i]);
const p = [0.91,0.503];
const ordinary2 = (a,b)=>((2n*BigInt(a)*10000n+BigInt(b))/(2n*BigInt(b)));
const out={
  xiamen:{
    cohort:{total:185,unilateral:163,bilateral:22,age_years_range:[14,76]},
    identical_n:subtotal.n===unilateral.n,
    table2_unilateral:unilateral,
    table3_by_nerve_order:["superior laryngeal","recurrent laryngeal","vagal"],
    table3_group_totals:nEach,
    table3_group_movements_close:byNerve.every((r,i)=>sum(r.slice(0,3))===nEach[i]),
    table3_group_closure_close:byNerve.every((r,i)=>sum(r.slice(3))===nEach[i]),
    table3_aggregate:subtotal,
    movement_same:subtotal.movement.every((v,i)=>v===unilateral.movement[i]),
    table3_minus_table2_closure:closedDelta,
    closure_tables_printed_p:p,
    table_p_above_0_05:p.map(x=>x>0.05),
    zh_abstract_signs:[">",">"],
    en_abstract_signs:["<","<"],
    vagal_reduced:{fraction:[3,33],exact_percent_fraction:[300,33],two_decimal_percent:Number(ordinary2(3,33))/100,table_printed:"9.09",both_abstracts_printed:"9.00"},
    superior_laryngeal_group:{n:12,reduced:6,fixed:6,reduced_two_decimal:Number(ordinary2(6,12))/100,fixed_two_decimal:Number(ordinary2(6,12))/100}
  },
  turkey_age_anchor:{n:28,age_years_range:[22,59],unilateral_neural_involvement:8,single_recurrent:3,single_superior:2,combined:3,subtotals_close:sum([3,2,3])===8}
};
if (!out.xiamen.identical_n || !out.xiamen.movement_same ||
    closedDelta[0] !== -1 || closedDelta[1] !== 1 ||
    out.xiamen.vagal_reduced.two_decimal_percent !== 9.09) {
  throw new Error("Check failed");
}
console.log(JSON.stringify(out,null,2));
