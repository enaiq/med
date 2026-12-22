import {readFileSync} from 'node:fs';

function calculate(v) {
  const a=v.displayed_layer;
  const minPoint=a.hr_hundredths*10-5;
  const maxUpper=a.high_hundredths*10+5;
  return {
    printed_point_minus_upper:(a.hr_hundredths-a.high_hundredths)/100,
    rounding_point_lower:minPoint/1000,
    rounding_upper_ceiling:maxUpper/1000,
    conservative_gap:(minPoint-maxUpper)/1000,
    same_whole_fields:JSON.stringify(v.consensus_whole)===JSON.stringify(v.official_author.whole)
  };
}

const v=JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(calculate(v),null,2)+'\n');
