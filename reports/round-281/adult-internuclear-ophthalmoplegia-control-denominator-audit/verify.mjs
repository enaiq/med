// Node.js. Offline. All inputs are group-level publication fields.
const source={projectY:{ms:{n:220,publishedCount:53,publishedPercent:24},controls:{n:110,publishedCount:19,publishedPercent:13}},
 conference:{eyeMovementInpatientCount:228,internuclearPublishedCount:13,internuclearPublishedPercent:5.7,strokePublishedCount:11,strokeSubcounts:[10,1]}};
const allInt=n=>Array.from({length:n+1},(_,i)=>i);
const nearestPercent=(k,n)=>Math.floor(100*k/n+.5);
const display=(k,n)=>100*k/n;
const {ms,controls}=source.projectY;
const c=source.conference;
const denominatorCandidates=allInt(1000).filter(n=>n>=controls.publishedCount&&nearestPercent(controls.publishedCount,n)===controls.publishedPercent);
const numeratorCandidates=allInt(controls.n).filter(k=>nearestPercent(k,controls.n)===controls.publishedPercent);
const out={source,projectY:{msExactPercent:display(ms.publishedCount,ms.n),controlExactPercent:display(controls.publishedCount,controls.n),
  controlNumeratorsCompatibleAtPrintedN:numeratorCandidates,
  denominatorsCompatibleAtPrintedControlCountUsingHalfUp:denominatorCandidates,
  denominatorsAtMostPrintedN:denominatorCandidates.filter(n=>n<=controls.n),
  percentageRoundingIntegerTies:denominatorCandidates.filter(n=>(200*controls.publishedCount)%n===0&&(200*controls.publishedCount/n)%2===1)},
 conference:{internuclearExactPercent:display(c.internuclearPublishedCount,c.eyeMovementInpatientCount),
  oneDecimalNearest:Math.round(display(c.internuclearPublishedCount,c.eyeMovementInpatientCount)*10)/10,
  strokeSum:c.strokeSubcounts.reduce((a,b)=>a+b,0)}};
if(numeratorCandidates.join()!=="14"||denominatorCandidates[0]!==141||denominatorCandidates.at(-1)!==152||
  out.projectY.denominatorsAtMostPrintedN.length||out.conference.strokeSum!==c.strokePublishedCount)throw Error("Count audit");
console.log(JSON.stringify(out,null,2));
