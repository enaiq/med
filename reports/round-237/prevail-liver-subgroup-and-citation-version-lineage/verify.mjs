import { readFileSync } from "node:fs";

export function verify(d) {
  const {registry:r,chinese2026:c,english2024:e,first:f,extended:x,liverSite:l}=d;
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const total=r.randomized.reduce((a,b)=>a+b,0);
  const numericProjection=o=>({medians:o.medians,hr:o.hr,p:o.p});
  const same=(o,n)=>eq(numericProjection(o),numericProjection(n));
  const ci=(o)=>({hr:o.hr,ci:o.ci,upperBelowOne:o.ci[1]<1,includesOne:o.ci[0]<=1&&1<=o.ci[1]});
  const out={
    registry:{nct:r.nct,adultMinimum:r.adultMinimum,randomized:r.randomized,total},
    liverEndpointContrast:{rPFS:ci(l.rPFS),OS:ci(l.OS)},
    sourceVersion:{explicit2024ReferenceIsFirst:e.referencedDoi===f.doi,explicit2024ReferenceIsExtended:e.referencedDoi===x.doi,englishNumericsMatchExtended:{rPFS:same(e.rPFS,x.rPFS),OS:same(e.OS,x.OS)},chineseNumericsMatchExtended:{rPFS:same(c.rPFS,x.rPFS),OS:same(c.OS,x.OS)},firstReport:{rPFS_HR:f.rPFS.hr,OS_HR:f.OS.hr,rateAt12MonthsPct:f.rPFS.rateAt12MonthsPct},extendedReport:{rPFS_HR:x.rPFS.hr,OS_HR:x.OS.hr,rPFSRole:x.rPFS.role,OSRole:x.OS.role}}
  };
  if(total!==r.bothArmsTotal||!out.liverEndpointContrast.rPFS.upperBelowOne||out.liverEndpointContrast.rPFS.includesOne||!out.liverEndpointContrast.OS.includesOne||out.liverEndpointContrast.OS.upperBelowOne||!out.sourceVersion.explicit2024ReferenceIsFirst||out.sourceVersion.explicit2024ReferenceIsExtended||!Object.values(out.sourceVersion.englishNumericsMatchExtended).every(Boolean)||!Object.values(out.sourceVersion.chineseNumericsMatchExtended).every(Boolean)||e.rPFS.hr===f.rPFS.hr||e.OS.hr===f.OS.hr)throw Error("Source-field audit failed");
  return out;
}

if(process.argv[1]) {
  const src=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
  console.log(JSON.stringify(verify(src),null,2));
}
