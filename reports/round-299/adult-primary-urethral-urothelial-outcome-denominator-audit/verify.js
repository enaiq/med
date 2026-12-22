"use strict";
const n = { records: 35, persons: 30, withFollowUp: 23 };
const deaths = 11;
const priorHistoryPersons = 23;
const reportedDeathPercent = 31;
const reportedPriorPercent = 77;
const whole = (k, n) => Math.floor((200*k+n)/(2*n));
const compare = Object.fromEntries(Object.entries(n).map(([role, denominator])=>[role,{
  denominator, numerator:deaths, ratioPercent:100*deaths/denominator,
  roundedWholePercent:whole(deaths,denominator),
  compatibleWithPublished31:whole(deaths,denominator)===reportedDeathPercent
}]));
const numeratorMatching35 = compare.records.compatibleWithPublished31;
const priorHistoryRate = 100*priorHistoryPersons/n.persons;
if(!numeratorMatching35 || compare.persons.compatibleWithPublished31 ||
   compare.withFollowUp.compatibleWithPublished31 || whole(priorHistoryPersons,n.persons)!==reportedPriorPercent)
  throw Error("ordinary positive integer-percent display replay failed");
console.log(JSON.stringify({
  doi:"10.1177/10668969211032481",n,deaths,label:"people who died of metastatic urothelial carcinoma",
  reportedDeathPercent,compare,
  priorUrothelialCarcinomaHistory:{persons:priorHistoryPersons, denominator:n.persons,
     percent:priorHistoryRate, roundedWholePercent:whole(priorHistoryPersons,n.persons)},
  conditions:"Candidate arithmetic for the same numerator across separately printed denominators; not reconstructed observed mortality."
},null,2));
