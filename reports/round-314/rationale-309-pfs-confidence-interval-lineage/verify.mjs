import { readFileSync } from 'node:fs';

const dataset = JSON.parse(readFileSync(new URL('./evidence.json', import.meta.url), 'utf8'));
function verify(d) {
  const {tang, early2021: early, update2022: updated,
    cancerCell2023Early: journalEarly, cancerCell2023Updated: journalUpdated,
    pei2023Early: positive} = d.digits100;
  const eq = (a, b) => a.length === b.length && a.every((x, i) => x === b[i]);
  return {
    tangEqualsWholeEarlier: eq(tang, early),
    tangEqualsWholeUpdated: eq(tang, updated),
    tangPointMatchesUpdated: tang[0] === updated[0],
    tangIntervalMatchesEarlier: eq(tang.slice(1), early.slice(1)),
    cancerCellEarlierMatchesAuthorAbstract: eq(journalEarly, early),
    cancerCellUpdatedMatchesAuthorAbstract: eq(journalUpdated, updated),
    hunanPublicationMatchesEarlier: eq(positive, early),
    randomizedGroupsSum: d.trial.arms.reduce((a, b) => a + b, 0),
    adultObservedRange: d.trial.observedAgeRange,
  };
}
const result = verify(dataset);
if (result.tangEqualsWholeEarlier || result.tangEqualsWholeUpdated ||
    !result.tangPointMatchesUpdated || !result.tangIntervalMatchesEarlier ||
    !result.cancerCellEarlierMatchesAuthorAbstract ||
    !result.cancerCellUpdatedMatchesAuthorAbstract ||
    !result.hunanPublicationMatchesEarlier ||
    result.randomizedGroupsSum !== dataset.trial.randomized) throw Error('role comparison');
process.stdout.write(JSON.stringify(result, null, 2) + '\n');
