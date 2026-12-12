# Numerical acceptance protocol

Run both frozen examples with seeds 2029 and 5153, 6,000 reflected IDs per run and one engine thread. Each reflected ID must be unique and have exactly one subsequent receiver-stage record, including explicit misses. Stage-1 IDs must map to all prescribed facets. The positive single-facet control must have zero misses. The four-facet case requires both hits and misses.

For every ray, compute the ideal specular direction and its intersection with the receiver plane from the paired mirror point. Classification uses the receiver rectangle. Require exact hit/miss matching on nonboundary rays. The comparison separately counts rays within 1e-8 m of a receiver edge and reports a failure for any disagreement there for this candidate. In each case require mirror and receiver coordinate errors no larger than 1e-8 m and incident/outgoing unit-direction errors no larger than 1e-8 in Euclidean norm.

For each facet allocation and interception fraction, require a difference from probability `p` no greater than `6 sqrt(p(1-p)/n) + 1/n`. For aggregate interception use the theoretical facet probabilities weighted by observed facet counts, add their independent conditional variances, and use six conditional standard deviations plus one aggregate count. This envelope is an engineering regression screen. It is not the confidence interval of a field measurement.
