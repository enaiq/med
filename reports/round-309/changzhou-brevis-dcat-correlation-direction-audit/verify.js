"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const check=x.comparisons.map(v=>{
  const tableDirection=Math.sign(Number(v.tableR));
  if(!tableDirection)throw Error("Zero or missing direction: "+v.tool);
  return {...v,tableDirection,wordingMatches:tableDirection===v.resultTextDirection};
});
const targets=check.filter(v=>v.role==="target"),controls=check.filter(v=>v.role==="control");
const data={source:x.relatedWork,targetDirectionDisagreements:targets.filter(v=>!v.wordingMatches).length,controlDirectionAgreements:controls.filter(v=>v.wordingMatches).length,targets,controls};
if(data.targetDirectionDisagreements!==2||data.controlDirectionAgreements!==4||targets.some(v=>v.column!=="Err"))throw Error("Unexpected alignment");
console.log(JSON.stringify(data,null,2));
