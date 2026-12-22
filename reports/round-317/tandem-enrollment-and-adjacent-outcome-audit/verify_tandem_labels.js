// node verify_tandem_labels.js [evidence.json]
function check(x) {
  const a = x.enrollment_roles, b = x.adjacent_entries;
  const sum = z => z.reduce((s,n) => s+n, 0);
  const nMatch = (z,w) => z.filter((v,i) => v === w[i]).length;
  const equal = (z,w) => z.length === w.length && nMatch(z,w) === z.length;
  const r = {
    domestic_enrollment_label: a.domestic_displayed_n,
    registry_enrollment: a.registry_actual_enrollment,
    ema_randomized: a.ema_randomized_total,
    ema_fas: sum(a.ema_fas_n),
    randomized_minus_fas: a.ema_randomized_total - sum(a.ema_fas_n),
    same_domestic_and_cited_pfs: equal(a.domestic_primary_pfs,a.author_primary_pfs),
    duplication_by_endpoint: {
      ttp: nMatch(b.printed_target.ttp,b.printed_other.ttp),
      os: nMatch(b.printed_target.os,b.printed_other.os)
    },
    tandem_os_matches_ema: equal(b.printed_target.os,b.official_target_os),
    egf_os_fields_different_from_tga: b.printed_other.os.length - nMatch(b.printed_other.os,b.official_other_os),
    egf_219_control: sum(b.official_other_comparison_n),
    egf_pfs_matches_its_own_cited_abstract: equal(b.printed_other_pfs,b.cited_other_primary_pfs)
  };
  if (r.domestic_enrollment_label !== r.ema_fas || r.ema_randomized !== r.registry_enrollment ||
      r.randomized_minus_fas !== a.ema_randomized_without_study_treatment_n ||
      r.duplication_by_endpoint.ttp !== 3 || r.duplication_by_endpoint.os !== 3 ||
      !r.tandem_os_matches_ema || r.egf_os_fields_different_from_tga !== 3 ||
      r.egf_219_control !== b.published_comparison_n[1] ||
      !r.egf_pfs_matches_its_own_cited_abstract || !r.same_domestic_and_cited_pfs) throw Error("Published-field comparison failed");
  return r;
}
if (typeof process !== "undefined" && typeof require === "function" && require.main === module) {
  const fs = require("node:fs"), path = require("node:path");
  const x = JSON.parse(fs.readFileSync(process.argv[2] || path.join(__dirname,"evidence.json"),"utf8"));
  process.stdout.write(JSON.stringify(check(x),null,2)+"\n");
}
