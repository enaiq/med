// Deliberately synthetic risk-set enumerator; inputs are published aggregate captions only.
// Run: node verify.mjs | cmp - results.json
"use strict";
const cap=16, printedEvents=4, printed=[714,536,429], months=[6,12,18];
const rounded=[...printed].map(x=>({lo:2*x-1,hi:2*x+1,base:2000}));
const truncated=[...printed].map(x=>({lo:x,hi:x+1,base:1000}));
function inside(n,d,w){return n*BigInt(w.base)>=d*BigInt(w.lo)&&n*BigInt(w.base)<d*BigInt(w.hi);}
function ext(loc,k) { return (loc[k]??=0, ++loc[k]); }
function calculate(windows){
 const stage=windows.map(()=>({})), individual=windows.map(()=>({})), endCountsByCut={};
 let masks=0; // Incremental exact fractions; all strictly descending prefixes with r>=2.
 const cuts=[], used=[];
 function advance(rMax,n,d){
   masks++;
   if(used.length) for(let j=0;j<windows.length;j++)if(inside(n,d,windows[j]))ext(individual[j],used.length);
   // At a valid prefix, this level may mark a horizon. Do not recurse all ways from here;
   // a second pass below checks strictly increasing cut positions for all published horizons.
   for(let r=rMax;r>=2;r--){
     used.push(r);advance(r-1,n*BigInt(r-1),d*BigInt(r));used.pop();
   }
 }
 advance(cap,1n,1n);
 let matchingStates=0;
 function match(rMax,n,d,j,k) {
   matchingStates++;
   if(j===windows.length)return;
   if(k>0 && inside(n,d,windows[j])) {
     ext(stage[j],k);cuts.push(k);
     if(j+1===windows.length)ext(endCountsByCut,cuts.join("/"));
     else for(let r=rMax;r>=2;r--)
       match(r-1,n*BigInt(r-1),d*BigInt(r),j+1,k+1);
     cuts.pop();
     // A strictly positive event jump changes probability by at least
     // its current value / 16; each printed rounding interval is thinner.
     // Still explore a same-window search independently below.
   }
   if(n*BigInt(windows[j].base)<d*BigInt(windows[j].lo))return;
   for(let r=rMax;r>=2;r--)
     match(r-1,n*BigInt(r-1),d*BigInt(r),j,k+1);
 }
 match(cap,1n,1n,0,0);
 const byCut=(k)=>Object.entries(k).sort((a,b)=>Number(a[0])-Number(b[0])).map(([k,v])=>({events:Number(k),prefixes:v}));
 return {all_positive_prefixes_including_start:masks, matching_call_count:matchingStates,
     individual_horizon_prefixes:individual.map(byCut),
     joint_prefixes_through_each_horizon:stage.map(byCut), final_matches_by_cumulative_event_counts:endCountsByCut,
     joint_matches_under_printed_event_cap:Object.entries(stage[2]).filter(([k])=>Number(k)<=printedEvents).reduce((s,[,v])=>s+v,0)};
}
function exactCrosscheck(windows){
 // Independent traversal: use subsets of {2,...,16}, compute probabilities
 // in descending order, and greedily mark the next target on that prefix.
 // No target may be skipped: after one jump the same target interval cannot recur.
 const maps={};
 for(let mask=0;mask<(1<<(cap-1));mask++){
   let n=1n,d=1n, i=0,j=0;const cuts=[];
   for(let r=cap;r>=2;r--)if(mask & (1<<(r-2))){
     i++;n*=BigInt(r-1);d*=BigInt(r);
     if(j<windows.length&&inside(n,d,windows[j])){cuts.push(i);j++;}
   }
   if(j===windows.length&&cuts.at(-1)===i){const k=cuts.join("/");ext(maps,k);}
 }
 return maps;
}
const near=calculate(rounded),floor=calculate(truncated);
if(JSON.stringify(near.final_matches_by_cumulative_event_counts)!==JSON.stringify(exactCrosscheck(rounded)))throw Error("Crosscheck nearest");
if(JSON.stringify(floor.final_matches_by_cumulative_event_counts)!==JSON.stringify(exactCrosscheck(truncated)))throw Error("Crosscheck truncation");
function nearTo(x,d){return Number(x.toFixed(d));}
function oneEventRisk(lo,hi){
 return Array.from({length:cap-1},(_,i)=>i+2).filter(r=> ((r-1)/r)>=lo&&((r-1)/r)<=hi);
}
const s6=[1427/2000,1429/2000],s12=[1071/2000,1073/2000],s18=[857/2000,859/2000];
const windows=[s6,[s12[0]/s6[1],s12[1]/s6[0]],[s18[0]/s12[1],s18[1]/s12[0]]];
const result={
 round:215, title:"出版汇总数：成人抗IgLON5病的复发Kaplan–Meier网格",
 published:{screening_frame:283, disease_n:24, n_centers:17, followup_n:cap, lost_followup_n:8, relapse_people:printedEvents,time_months:months,
 rfs:printed.map(v=>v/1000), followup_person_months:342, followup_mean_months:21.4,
 within_labelled_group_long_term:14, labelled_group_in_last_followup_difference_analysis:12+4},
 nearest_half_up:near, uniform_three_decimal_truncation_sensitivity:floor,
 positive_controls:{number_followed_plus_lost:16+8, followed_relapse_percent:100*4/16, mean_followup_months:342/16, person_years:342/12,
 improvement_percent_in_14:nearTo(100*10/14,6), clinical_subgroup_sum:12+4},
 analytic_check:{at_most_one_jump_per_later_window_if_max4:true, one_event_compatible_risk_sets_by_window:windows.map(w=>oneEventRisk(...w)),
 conservative_ratio_intervals:windows.map(row=>row.map(x=>nearTo(x,12)))}
};
if(near.all_positive_prefixes_including_start!==32768||
   near.joint_matches_under_printed_event_cap!==0||
   JSON.stringify(near.final_matches_by_cumulative_event_counts)!=='{"4/6/7":3}'||
   floor.joint_matches_under_printed_event_cap!==0) throw Error("Expected bounded outputs");
console.log(JSON.stringify(result,null,2));
