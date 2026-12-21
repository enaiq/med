const cases={CT:[697,714,333,920],MRI:[539,860,422,907],Combined:[654,772,354,921]};
const ok=(num,den,v)=>den>0 && 2000*num>=(2*v-1)*den && 2000*num<(2*v+1)*den;
const scan=(N,v)=>{let rows=[];for(let p=1;p<N;p++)for(let tp=0;tp<=p;tp++){if(!ok(tp,p,v[0]))continue;for(let n=1;n<=N-p;n++)for(let tn=0;tn<=n;tn++){let fn=p-tp,fp=n-tn;if(ok(tn,n,v[1])&&ok(tp,tp+fp,v[2])&&ok(tn,tn+fn,v[3]))rows.push({TP:tp,FN:fn,TN:tn,FP:fp,n:p+n});}}return rows;};
const independentControl={TP:12,FN:2,TN:45,FP:3,n:62};
const answer={publicationN:209,compatible:Object.fromEntries(Object.entries(cases).map(([k,v])=>[k,scan(209,v)])),independentControl};
console.log(JSON.stringify(answer,null,2));
