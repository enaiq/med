// Verify from printed aggregate values only, no external input. Run: node verify.mjs.
const z95=1.959963984540054;
function check(b,msg){if(!b) throw Error(msg);}
function normalTwoSided(z){
  // erf power series converges rapidly for all z used here (< 3).
  const x=Math.abs(z)/Math.sqrt(2);
  let term=x, sum=x;
  for(let n=1;n<75;n++){term*=-x*x/n;sum+=term/(2*n+1);}
  return 1-2*sum/Math.sqrt(Math.PI);
}
function wald(row){
  const [id,point,lo,hi,p]=row;
  const v=[point,lo,hi].map(Number);
  const d=[point,lo,hi].map(x=>0.5*Math.pow(10,-(x.split(".")[1]?.length||0)));
  const [pt,l,h]=v;
  const [dp,dl,dh]=d;
  const g=Math.sqrt(l*h), se=Math.log(h/l)/(2*z95);
  const bounds=[Math.sqrt((l-dl)*(h-dh)),Math.sqrt((l+dl)*(h+dh))];
  const pointRange=[pt-dp,pt+dp];
  const seMin=Math.log((h-dh)/(l+dl))/(2*z95);
  const seMax=Math.log((h+dh)/(l-dl))/(2*z95);
  const printP=normalTwoSided(Math.log(pt)/se);
  return {id, printed:[point,lo,hi,p], log_wald_geometric_center:g,
    point_display_range:pointRange, center_display_range:bounds,
    center_ranges_overlap:Math.max(bounds[0],pointRange[0])<=Math.min(bounds[1],pointRange[1]),
    se_from_interval:se, wald_p_using_point_and_width:printP,
    wald_p_range_allowing_input_rounding:[
      normalTwoSided(Math.log(pt+dp)/seMin),normalTwoSided(Math.log(pt-dp)/seMax)],
    wald_p_using_interval_center_and_width:normalTwoSided(Math.log(g)/se)};
}
function pct1(q){return (q/10).toFixed(1);}
function roundEach(x,d){return pct1(Math.floor((2000*x+d)/(2*d)));}
function wholeRow(cells,d){
  const a=cells.map((x,i)=>({i,floor:Math.floor(1000*x/d),rem:(1000*x)%d}));
  let places=1000-a.reduce((s,x)=>s+x.floor,0);
  const ordered=[...a].sort((u,v)=>v.rem-u.rem||u.i-v.i);
  for(let i=0;i<places;i++)ordered[i].floor++;
  return a.map(x=>pct1(x.floor));
}
const shanghai=[
  ["recurrence_contrast_1","4.992","1.533","16.252","0.008"],
  ["schulte_stage_III","9.600","1.12","82.322","0.039"],
  ["schulte_high_risk","5.466","1.448","20.628","0.012"],
  ["other_initial_care_team","4.992","1.496","15.037","0.008"]
].map(wald);
check(shanghai[0].printed[0]===shanghai[3].printed[0]&&shanghai[0].printed[3]===shanghai[3].printed[3],"Printed repetition");
check(shanghai[0].center_ranges_overlap&&shanghai[1].center_ranges_overlap&&shanghai[2].center_ranges_overlap&&!shanghai[3].center_ranges_overlap,"Center checks");
check(shanghai[3].wald_p_range_allowing_input_rounding[1]<.0075,"Last row printed point and interval width miss printed P rounding");
check(shanghai[3].wald_p_using_interval_center_and_width.toFixed(3)==="0.008","Last row interval center/control only");
const beijing=[[63,[58,2,3],["92.1","3.2","4.7"]],
  [68,[18,24,26],["26.5","35.3","38.2"]],
  [39,[38,1,0],["97.4","2.6","0.0"]]].map(([group, counts, printed_percent])=>{
  check(counts.reduce((s,n)=>s+n,0)===group,"Closed cohort subset");
  const independent_rounding=counts.map(x=>roundEach(x,group));
  const rounded_to_row_total_100=wholeRow(counts,group);
  check(JSON.stringify(rounded_to_row_total_100)===JSON.stringify(printed_percent),"Total-constrained rounding control");
  return {group,counts,printed_percent,independent_rounding,rounded_to_row_total_100};
});
check(beijing.reduce((s,r)=>s+r.group,0)===170,"Beijing reported total");
check(beijing[0].independent_rounding[2]==="4.8","Small difference explained by rounding convention");
const link={beijing_2026_people:170,beijing_2025_people:34,
  beijing_2025_reported_cases:48,beijing_2025_suspicious_lesions:103};
console.log(JSON.stringify({shanghai,beijing,link},null,2));
