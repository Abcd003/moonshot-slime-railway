# Beat the slime mould — entry

`entry.py` designs a railway from population cells and peaks only.

Recipe: candidate terminals are the peaks plus greedily spaced dense
population centres; candidate links are Delaunay/kNN edges. Starting from a
population-discounted shortest-path tree joining the peaks, links are added
greedily by marginal benefit (newly covered people, detour reduction over
peak pairs, bridge kilometres eliminated) per km, then pruned by
best-improvement removal. Coverage/detour/cut-off targets adapt to how
concentrated the population is. Deterministic, no stored networks.

Practice score (kit scorer): 79.8, beating the real railway in 5/5 cities
(Berlin 53.5, Madrid 78.1, Seoul 72.8, Vienna 80.1, Warsaw 114.4).

## Submission text
Practice score: 79.8 (beats the real railway in 5/5 practice cities)
Candidate terminals are the peaks plus greedily spaced dense population centres, linked by Delaunay/kNN edges. Starting from a population-discounted shortest-path tree joining the peaks, links are added greedily by marginal benefit per km (newly covered people, detour reduction, bridge kilometres eliminated), then pruned by best-improvement removal, with coverage/detour/cut-off targets adapting to population concentration.
Biggest track-saving change: concentration-adaptive targets plus benefit-per-km greedy growth and pruning, cutting total track far below the real networks while keeping coverage and directness.
Expected failure point: a final city with very dispersed or polycentric population where adaptive targets misjudge concentration, causing excess track or a missed coverage/directness test.
