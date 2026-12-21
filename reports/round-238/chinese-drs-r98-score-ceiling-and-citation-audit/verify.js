// Node.js 18+，只读同目录公开书面标尺数字。
"use strict";
const fs=require("node:fs"), path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const h=x.hao_review_table2,d=x.developer_article,b=x.adult_application_crosscheck,u=x.huang_original_public_index_before_full_access_limit;
const must=(v,m)=>{if(!v)throw Error(m);};
const a=h.severity_component,c=h.diagnostic_component;
const listed_min=a.terms*a.per_term_range[0]+c.terms*c.same_per_term_range_as_printed[0];
const listed_severity_cap=a.terms*a.per_term_range[1],listed_diagnostic_cap=c.terms*c.same_per_term_range_as_printed[1];
const listed_cap=listed_severity_cap+listed_diagnostic_cap;
must(listed_min===0&&listed_cap===45&&h.stated_total_range[1]===46,"same-row scale");
must(d.severity_max===listed_severity_cap&&d.total_max===b.range_total[1]&&d.severity_terms===b.severity_terms
  &&d.diagnostic_terms===b.diagnostic_terms&&d.severity_terms+d.diagnostic_terms===16,"source scale identity");
const diagnosticNeeds=d.total_max-d.severity_max;
const capChoices=[];
const sums=(i,k,v)=>{
 if(i===b.diagnostic_terms){if(k===diagnosticNeeds)capChoices.push(v.slice().sort((x,y)=>x-y));return;}
 for(const z of b.diagnostic_term_upper_support)sums(i+1,k+z,[...v,z]);
};
sums(0,0,[]);
const sortedChoices=[...new Set(capChoices.map(a=>JSON.stringify(a)))].map(v=>JSON.parse(v));
must(JSON.stringify(sortedChoices)==="[[2,2,3]]","published mixed maxima mathematical closure");
const hRate=h.adjacent_paragraph_citation_51;
must(hRate.doi===u.doi&&hRate.sens_percent===u.sens_percent&&hRate.spec_percent===u.spec_percent,"citation triad");
const o={table_2_structure:{
 severity_stated_range_contribution:[0,listed_severity_cap],diagnostic_stated_range_contribution:[0,listed_diagnostic_cap],
 entire_listed_upper_bound:listed_cap,entire_printed_upper_bound:h.stated_total_range[1],
 upper_bound_delta:h.stated_total_range[1]-listed_cap},
 original_structure:{source_severity_upper:d.severity_max,source_total_upper:d.total_max,diagnostic_contribution_to_max:diagnosticNeeds,
  unordered_conditional_maxima_from_mixed_caps:sortedChoices},
 threshold_fields:{hao_table_2_printed:h.stated_positive_label,huang_index_total_cutoff:u.reported_total_threshold,
  natively_printed_performance_matching_citation:[u.sens_percent,u.spec_percent]}};
console.log(JSON.stringify(o,null,2));
