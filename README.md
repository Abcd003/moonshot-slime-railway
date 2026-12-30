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
