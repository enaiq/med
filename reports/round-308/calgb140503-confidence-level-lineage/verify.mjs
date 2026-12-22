import {readFileSync} from 'node:fs';

function compare(b) {
  return {
    fields:b.fields.map((f,i)=>({
      endpoint:f.label, hazard_ratio:f.hr, reported_limits:f.limits,
      author_level_percent:f.source_level, media_level_percent:f.media_level,
      institution_level_percent:b.controls.institution.levels[i],
      media_minus_author_percentage_points:f.media_level-f.source_level
    })),
    formal_chinese_journal_randomized_total:b.controls.journal.randomized.reduce((a,c)=>a+c,0)
  };
}

const b=JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(compare(b),null,2)+'\n');
