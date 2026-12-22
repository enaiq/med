"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const results=x.published_abstract_fields.map(y=>{
  const [a,b]=y.printed_endpoints.map(Number);
  const halfPrintedPlace=.005;
  return {label:y.name,printed_direction:y.text_direction,
    lower_display_range:[a-halfPrintedPlace,a+halfPrintedPlace],
    upper_display_range:[b-halfPrintedPlace,b+halfPrintedPlace],
    literal_signed_range_spans_zero:a<0&&b>0,
    printed_direction_matches_all_reported_endpoint_signs:y.text_direction==="negative"?(a+halfPrintedPlace<0&&b+halfPrintedPlace<0):(a-halfPrintedPlace>0&&b-halfPrintedPlace>0)};
});
console.log(JSON.stringify(results,null,2));
