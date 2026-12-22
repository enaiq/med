// Ordinary equal-weight one-way ANOVA, public aggregate Table 3 only.
const info = {
  "n": [
    297,
    411,
    71
  ],
  "table3": [
    {
      "row": "Depression",
      "row_zh": "抑郁",
      "mean_printed": [
        "62.61",
        "64.27",
        "69.03"
      ],
      "sd_printed": [
        "10.90",
        "7.44",
        "13.62"
      ],
      "F_printed": "25.92",
      "p_printed": "<0.001"
    },
    {
      "row": "Fatigue",
      "row_zh": "疲劳",
      "mean_printed": [
        "43.48",
        "57.72",
        "62.75"
      ],
      "sd_printed": [
        "8.90",
        "10.92",
        "6.71"
      ],
      "F_printed": "219.66",
      "p_printed": "<0.001"
    },
    {
      "row": "Pain interference",
      "row_zh": "疼痛干扰",
      "mean_printed": [
        "51.41",
        "62.05",
        "65.16"
      ],
      "sd_printed": [
        "13.00",
        "10.58",
        "7.34"
      ],
      "F_printed": "90.25",
      "p_printed": "<0.001"
    },
    {
      "row": "Social participation",
      "row_zh": "社会参与能力",
      "mean_printed": [
        "54.23",
        "43.01",
        "39.18"
      ],
      "sd_printed": [
        "10.54",
        "10.70",
        "8.51"
      ],
      "F_printed": "120.86",
      "p_printed": "<0.001"
    },
    {
      "row": "Cognitive function",
      "row_zh": "认知功能",
      "mean_printed": [
        "51.57",
        "42.15",
        "38.83"
      ],
      "sd_printed": [
        "9.67",
        "9.81",
        "7.15"
      ],
      "F_printed": "102.59",
      "p_printed": "<0.001"
    },
    {
      "row": "Physical function",
      "row_zh": "躯体功能",
      "mean_printed": [
        "46.44",
        "36.03",
        "34.09"
      ],
      "sd_printed": [
        "11.75",
        "9.16",
        "9.50"
      ],
      "F_printed": "101.02",
      "p_printed": "<0.001"
    }
  ]
};
const d = 0.005;
const sum = a => a.reduce((s, x) => s+x, 0);
const n = info.n, N = sum(n);
const df1 = n.length - 1, df2 = N - n.length;
const p = f => Math.exp(-df2 / 2 * Math.log1p(2*f/df2)); // F survival for df1=2.
const wss = s => sum(s.map((x,i)=>(n[i]-1)*x*x));
const bss = (m, delta = 0) => {
  let total = 0;
  for(let i=0;i<n.length;i++) for(let j=i+1;j<n.length;j++) {
    const a=Math.max(0, Math.abs(m[i]-m[j])+delta);
    total += n[i]*n[j]*a*a/N;
  }
  return total;
};
const ratio = (B,W) => B/df1/(W/df2);
const results = info.table3.map(row => {
  const m=row.mean_printed.map(Number), s=row.sd_printed.map(Number), f=Number(row.F_printed);
  const grand = sum(m.map((x,i)=>x*n[i]))/N;
  const diff = m.map(x=>x-grand);
  // Each group mean minus the grand mean moves by at most 2d.
  // Its sign fixes the corresponding BSS partial derivative's sign across the box.
  if(diff.some(x=>Math.abs(x)<=2*d) || s.some(x=>x<=d)) throw new Error("Unsafe endpoint reduction");
  const minB = bss(m.map((x,i)=>x-d*Math.sign(diff[i])));
  const maxB = bss(m.map((x,i)=>x+d*Math.sign(diff[i])));
  const minW = wss(s.map(x=>x-d)), maxW = wss(s.map(x=>x+d));
  const tight = [ratio(minB,maxW),ratio(maxB,minW)];
  const loose = [ratio(bss(m,-2*d),maxW),ratio(bss(m,2*d),minW)];
  const B=bss(m), W=wss(s), F=ratio(B,W);
  const printed_rounding=[f-d,f+d];
  return {...row, grand_mean:grand, between_ss:B, within_ss:W, conservative_Rounding_Bounds:loose,
    tight_Rounding_Bounds_Closure:tight, F_at_printed_means_and_sds:F,
    printed_F_rounding_interval:printed_rounding,
    printed_F_interval_intersects_tight_bounds:printed_rounding[0]<tight[1] && printed_rounding[1]>tight[0],
    F_right_tail_at_printed_means_and_sds:p(F), F_right_tail_at_printed_F_assuming_same_df:p(f)
  };
});
console.log(JSON.stringify({group_sizes:n,N,df:[df1,df2],results},null,2));
