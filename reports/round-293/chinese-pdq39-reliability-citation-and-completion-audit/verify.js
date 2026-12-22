/* Reproduce the public α endpoint comparison and nearest one-decimal completion grid. */
"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const o=x.original,q=x.downstream,n=o.baseline_n,printed=o.printed_all_items_completed_percent_x10;
const lb=(2*printed-1)*n, ub=(2*printed+1)*n, matching=[];
for(let k=0;k<=n;k++){const a=2000*k;if(a>=lb&&a<ub)matching.push(k);}
const innerUpper=Math.max(...o.table_2_8_domain_alpha),innerLower=Math.min(...o.table_2_8_domain_alpha);
const joined=[...o.table_2_8_domain_alpha,o.table_2_summary_index_alpha];
const range=[Math.min(...joined),Math.max(...joined)];
if(matching.length||range.some((v,i)=>v!==o.abstract_alpha_range[i])||q.referenced_doi_exact!==o.doi)throw Error("Primary reference controls failed.");
console.log(JSON.stringify({alpha:{reported_abstract:o.abstract_alpha_range,reported_8_domains_minmax:[innerLower,innerUpper],reported_index:o.table_2_summary_index_alpha,all_9_table_rows_minmax:range,printed_downstream:q.quoted_alpha_range,quoted_lower_delta:+(q.quoted_alpha_range[0]-range[0]).toFixed(4),doi_matches:q.referenced_doi_exact===o.doi},baseline_completion:{n,printed_percent:printed/10,compatible_integer_count_window:[lb/2000,ub/2000],matching_if_full_n:matching,known_missing_people:o.named_missing_people,if_all_in_same_baseline_sample_and_exhaustive:{complete:n-o.named_missing_people,percent:(n-o.named_missing_people)/n*100},separate_retest_returns:o.retest_returns}},null,2));
