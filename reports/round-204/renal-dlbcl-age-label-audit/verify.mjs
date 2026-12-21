const sum=x=>x.reduce((a,b)=>a+b,0); console.log(JSON.stringify({pathologyN:sum([3,8]),stageN:sum([4,4,1,2]),citedAge:57.2,followupMedianMonths:21},null,2));
