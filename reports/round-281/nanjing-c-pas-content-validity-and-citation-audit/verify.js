"use strict";
const {readFileSync}=require("node:fs");
const {join}=require("node:path");
const {nanjing:q}=JSON.parse(readFileSync(join(__dirname,"inputs.json"),"utf8"));
const candidates=(n,p)=>{
 const scale=10**q.printed_cvi_decimal_places, display=Math.round(p*scale);
 return Array.from({length:n+1},(_,i)=>i).filter(k=>2*Math.abs(scale*k-display*n)<=n);
};
const n=q.scale_items,k=q.experts, close=x=>Number(x.toFixed(10));
const avgN=n*k, aspN=n*q.rating_aspect_count;
console.log(JSON.stringify({
 rounded_s_cvi_shows:q.published_s_cvi,
 universal_full_item_count_candidates:candidates(n,q.published_s_cvi),
 highest_universal_if_at_least_one_item_lacks_unanimity:close((n-1)/n),
 smallest_published_item_cvi_count_candidates:candidates(k,q.published_i_cvi_range[0]),
 alternative_equal_vote_mean_count_candidates:candidates(avgN,q.published_s_cvi),
 alternative_equal_vote_mean_example:{agreement_count:70,total:avgN,ratio:close(70/avgN)},
 alternative_three_aspect_pooled_universal_candidates:candidates(aspN,q.published_s_cvi),
 alternate_aspect_mean_example:{agreement_units:35,total:aspN,ratio:close(35/aspN)},
 patient_completion_pct:close(100*q.patients_completed/q.patients_recruited),
 patient_completion_pct_nearest_whole:Math.round(100*q.patients_completed/q.patients_recruited)
},null,2));
