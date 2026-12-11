// Per benchmark set, shown in its Machine and settings card on Brewing history:
// where it was run (`where`, a sentence with one link) and how its instances were
// chosen. Keyed by the set name (data/runs/<set>/); a set without an entry shows neither.
export const selections = {
  "isdm-benchmark": {
    where: {
      before: "All experiments were run on the ",
      link: "ISDM cluster",
      href: "https://isdm.umontpellier.fr/",
      after: " of the Université de Montpellier, one run per core with one thread, 16 GB of memory and one hour.",
    },
    text: [
      "The 400 instances are drawn from BOBILib. Each instance was placed in a category by the solve time of Beers 0.4.0 with the literature preset (--preset literature, one thread, 3,600 s limit, run on another machine). Infeasible instances and runs that stopped at the memory limit were left out.",
      "Each category was to get 80 instances, drawn at random with a fixed seed. The three middle categories hold fewer than 80 and are taken whole; the remaining places are shared equally between the first and the last category.",
    ],
    head: ["Solve time of 0.4.0 (literature)", "Chosen", "Eligible"],
    rows: [
      ["t ≤ 900 s", 188, 2196],
      ["900 s < t ≤ 1,800 s", 10, 10],
      ["1,800 s < t ≤ 2,700 s", 12, 12],
      ["2,700 s < t ≤ 3,600 s", 3, 3],
      ["Not solved in 3,600 s", 187, 341],
    ],
  },
};
