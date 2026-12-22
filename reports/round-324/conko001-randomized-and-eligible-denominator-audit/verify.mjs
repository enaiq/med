import {readFileSync} from "node:fs";
const d=JSON.parse(readFileSync(new URL("./evidence.json",import.meta.url),"utf8"));
function verify(d){
const a=d.author,c=d.consensus,k=d.comparison;
const sum=a=>a.reduce((u,v)=>u+v,0);
if(sum(a.randomized.arms)!==a.randomized.total||
   sum(a.eligible_intent_to_treat.arms)!==a.eligible_intent_to_treat.total||
   k.total_enrollment!==a.randomized.total||k.itt_total!==a.eligible_intent_to_treat.total||
   c.printed_randomized!==a.eligible_intent_to_treat.total||c.printed_randomized===a.randomized.total||
   c.references.find(x=>x.number===26).doi!==a.doi) throw Error("Role check");
return {
  consensus_printed_randomized:c.printed_randomized,author_randomized:a.randomized,
  author_eligible_itt:a.eligible_intent_to_treat,difference_between_published_total_roles:a.randomized.total-c.printed_randomized,
  arm_difference:a.randomized.arms.map((v,i)=>v-a.eligible_intent_to_treat.arms[i]),
  comparison_published_counts:[k.total_enrollment,k.itt_total]
};
}
process.stdout.write(JSON.stringify(verify(d),null,2)+"\n");
