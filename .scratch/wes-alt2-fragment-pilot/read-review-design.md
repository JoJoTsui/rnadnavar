# Exact-site read review design

The released workflow and the overlap-corrected pileup leave 21 positive corroboration leads and two adequately covered alternate-run absences unresolved. The remaining question answerable from the existing BAMs is how much of that ALT evidence comes from distinct templates and whether multiple technical warning signals recur.

| Design question | Decision |
| --- | --- |
| Which observations enter? | Review all 23 queued exact sample-alleles, fixed before inspecting read geometry. Use the source and alternate tumor and matched normal DNA BAMs from the SHA-bound training manifests. |
| How are reads counted? | Require a primary proper-pair alignment, MAPQ and stored base quality of at least 20, and a matching base at the exact reference coordinate. Group accepted records by read group and query name inside each BAM. Report raw counts and geometry separately from the original BAQ/overlap-corrected observations. |
| How is a suspected artifact described? | Report ALT confined to one template, both mates supporting the same allele, disagreement between accepted mates, a supporting base within five observed bases of an end, and soft-clipping. Compare patterns in the two separate tumor runs. A shared pattern is a lead to inspect, and can occur at a true allele. |
| What supports label admission? | Existing frozen admission rules and separately reviewed evidence govern it. A geometry flag, a VCF absence, or insufficient coverage supplies no artifact or biological classification on its own. A known specimen relationship is still necessary for interpreting covered absences across tumors. |
| What about benchmarking? | The inspected GIAB inputs still provide SEQC2 technical replication and HG008 WGS/RNA exploration. The primary pilot needs independently callable WES/RNA truth and exact workload release. |
