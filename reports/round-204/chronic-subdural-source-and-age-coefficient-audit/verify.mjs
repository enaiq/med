const title = "Wei et al., DOI 10.3390/brainsci16101099, section 3.2 and table 2";
const coefficient = {printedFormulaAge70to80:0.4043,printedFormulaAgeOver80:0.4043,printedTableAge70to80:0.4043,printedTableAgeOver80:0.9064};
const results={title,coefficient,orRounded:Object.fromEntries(Object.entries(coefficient).map(([k,v])=>[k,Number(Math.exp(v).toFixed(5))])),tableVsFormulaOver80Ratio:Number(Math.exp(coefficient.printedTableAgeOver80-coefficient.printedFormulaAgeOver80).toFixed(5)),trainingN:92+540,trainingEventPercent:Number((100*92/632).toFixed(1))};
console.log(JSON.stringify(results,null,2));
