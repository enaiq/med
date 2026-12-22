// Deterministic calculation from the printed group-level coefficients.
const r = -.436, direct = -.324, indirect = -.072, total = -.396;
const model5Fatigue = -.224, model5Interaction = .095;
const round3 = x => +x.toFixed(3);
const slopes = [-1, 1].map(z=> round3(model5Fatigue + z*model5Interaction));
console.log(JSON.stringify({
  printed: {pearsonR:r, discussionDirectPredictionCoefficient:r, model1Fatigue:total, model3Fatigue:direct,
    table3Direct:direct, table3Indirect:indirect, table3Total:total, proseInteractionModel:4, tableInteractionModel:5,
    model5Fatigue, model5Interaction, printedSlopes:[-.319,-.129]},
  conditionalSameModelSlopesAtMinusAndPlusOne: slopes,
  printedDirectPlusIndirectRoundedToThree: round3(direct+indirect),
  printedIndirectSharePercent: 100*indirect/total
},null,2));
