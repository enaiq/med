// Reproduce published group arithmetic and the conditional one-path product.
const fromSupportToFear = -.533, fromFearToRisk = .284, printedIndirect = -.146;
const fromSupportToEndpointDirect = -.640, returned = 246, distributed = 251;
const three = v => [v-.0005, v+.0005];
const ps = three(fromSupportToFear).flatMap(a => three(fromFearToRisk).map(b => a*b));
const roundedProduct = [Math.min(...ps),Math.max(...ps)];
const roundedPrint = three(printedIndirect);
console.log(JSON.stringify({
  published_fields: {fromSupportToFear, fromFearToRisk, printedIndirect, fromSupportToEndpointDirect, returned, distributed},
  possible_same_linear_single_path_product: fromSupportToFear*fromFearToRisk,
  rounding_envelope_of_single_path_product: roundedProduct,
  printed_indirect_rounding_envelope: roundedPrint,
  overlap: Math.min(roundedProduct[1],roundedPrint[1])>Math.max(roundedProduct[0],roundedPrint[0]),
  response_pct: 100*returned/distributed
},null,2));
