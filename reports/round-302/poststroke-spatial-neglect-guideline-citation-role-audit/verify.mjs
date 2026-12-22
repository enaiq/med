function countsAtPrintedOneDecimal(n, printedTenths) {
  return Array.from({length:n+1},(_,k)=>k).filter(k=>2*Math.abs(1000*k-printedTenths*n)<n);
}
const n=74;
const row=(label,tenths)=>({
 label,denominator:n,printed_percent:(tenths/10).toFixed(1),
 matching_numerators:countsAtPrintedOneDecimal(n,tenths),
 recomputed_percent:countsAtPrintedOneDecimal(n,tenths).map(k=>+(100*k/n).toFixed(8))
});
console.log(JSON.stringify({source:"Chen et al. author abstract",abstract_roles:[
 row("recognized by at least one clinician group",932),
 row("discussed in multidisciplinary team conferences",311)
]},null,2));
