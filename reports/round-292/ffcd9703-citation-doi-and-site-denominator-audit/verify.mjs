import {readFileSync} from "node:fs";

function verify(e) {
  const d=e.domestic, f=e.records.french, m=e.records.author_meeting, p=e.records.author_preliminary, b=e.records.british;
  const n=m.n;
  if (!Number.isInteger(n) || n<=0) throw Error('positive fixed denominator expected');
  const hits=pct=>Array.from({length:n+1},(_,i)=>i).filter(i=>200*i>=n*(2*pct-1)&&200*i<n*(2*pct+1));
  const [G,C,L]=m.published_integer_pct.map(hits);
  const tuples=[];
  for(const g of G) for(const c of C) for(const l of L) if(g+c+l===n) tuples.push([g,c,l]);
  const sums=[...new Set(tuples.map(([,c,l])=>c+l))].sort((a,b)=>a-b);
  const [d15,d16]=d.bibliography;
  const result={
    label_check:{same_doi_printed_15_and_16:d15.printed_doi===d16.printed_doi,printed_16_links_to_french:d16.printed_doi===f.doi,british_locator_matches_metadata:d16.year===b.year&&d16.volume===b.volume&&d16.pages===b.pages,proper_british_doi:b.doi},
    denominator:n, sum_of_randomized_arms:f.arm_n.reduce((a,v)=>a+v,0),
    full_total_rounding_tuples_in_2007_label_order:tuples, compatible_C_plus_LE:sums,
    domestic_fraction_percent_one_decimal:(100*d.body_site_fraction[0]/d.body_site_fraction[1]).toFixed(1),
    domestic_numer_in_candidate_sums:sums.includes(d.body_site_fraction[0]),
    author_site_printed_percent_equal_at_both_meetings:m.n===p.n&&m.published_integer_pct.every((v,i)=>v===p.published_integer_pct[i])
  };
  if(!Object.values(result.label_check).every(Boolean)||result.denominator!==result.sum_of_randomized_arms||sums.length!==3||!result.author_site_printed_percent_equal_at_both_meetings||result.domestic_numer_in_candidate_sums||d.body_site_fraction[1]!==n||Number(result.domestic_fraction_percent_one_decimal)!==d.reported_pct)throw Error('published metadata or conditional grid mismatch');
  return result;
}

const e=JSON.parse(readFileSync(new URL("./evidence.json",import.meta.url),"utf8"));
process.stdout.write(JSON.stringify(verify(e),null,2)+"\n");
