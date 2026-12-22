"use strict";
// Reproduce only the two public group-level labels under a shared Kaplan–Meier curve per endpoint.
const fiveYearsMonths=5*12;
const medianDefinitionPercent=50;
const medianDisplayHalfStepMonths=0.05;
const wholePercentHalfStep=0.5;
const replay=(medianMonths,printedFiveYearsPercent)=> {
  const medianUpper=medianMonths+medianDisplayHalfStepMonths;
  const fallsBeforeLandmark=medianUpper<fiveYearsMonths;
  const lowerFiveYear=printedFiveYearsPercent-wholePercentHalfStep;
  const conditionalCap=fallsBeforeLandmark?medianDefinitionPercent:null;
  return {
    printed_median_months: medianMonths.toFixed(1),
    median_rounding_upper_months: medianUpper,
    median_before_landmark_even_after_rounding: fallsBeforeLandmark,
    printed_five_year_percent: printedFiveYearsPercent,
    five_year_percent_rounding_lower:lowerFiveYear,
    five_year_percent_cap_for_same_curve:conditionalCap,
    minimum_gap_percentage_points:conditionalCap===null?null:lowerFiveYear-conditionalCap
  };
};
const output={
  cohort:{n:71,printed_age_range_years:[22,74],publication_pmid:26191263},
  five_year_landmark_months:fiveYearsMonths,
  RFS:replay(40.0,81),
  PFS:replay(42.0,85)
};
if(output.RFS.minimum_gap_percentage_points!==30.5||output.PFS.minimum_gap_percentage_points!==34.5)
  throw Error("Printed phase/time anchors disagree with the calculation inputs.");
console.log(JSON.stringify(output,null,2));
