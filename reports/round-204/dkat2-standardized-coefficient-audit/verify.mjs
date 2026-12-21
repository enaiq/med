const range=(b,beta,y)=>[(beta-.0005)*(y-.005)/(b+.0005),(beta+.0005)*(y+.005)/(b-.0005)];
const CODE=range(1.302,.415,8.98),ADCQ=range(.134,.199,1.96);
console.log(JSON.stringify({CODE,ADCQ,gap:ADCQ[0]-CODE[1]},null,2));
