import {readFileSync} from 'node:fs';

function verify(e) {
  const rounded = (k,n,digits) => {
    const scale = 10 ** digits;
    return Math.floor((200 * scale * k + n) / (2 * n)) / scale;
  };
  const arms = e.arms.map(a => ({
    label: a.label,
    n: a.randomized,
    exact_percent: 100 * a.unstarted / a.randomized,
    one_decimal: rounded(a.unstarted,a.randomized,1),
    printed_bjcanc: a.printed_unstarted_percent_bjcanc,
    printed_author: a.printed_unstarted_percent_author,
    local_progression_round_percent: rounded(a.local_progression_count,a.randomized,0),
    local_progression_printed_percent: a.printed_local_progression_percent
  }));
  const b=e.arms[1];
  const possible_b_denominators = Array.from({length:b.randomized-b.unstarted+1},(_,i)=>i+b.unstarted)
    .filter(n=>rounded(b.unstarted,n,1)===b.printed_unstarted_percent_author);
  return {
    randomized_total: e.arms.reduce((s,a)=>s+a.randomized,0),
    arms,
    possible_b_denominators_if_bounded_by_randomized_count: possible_b_denominators
  };
}

const evidence=JSON.parse(readFileSync(new URL('./evidence.json', import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(verify(evidence),null,2)+'\n');
