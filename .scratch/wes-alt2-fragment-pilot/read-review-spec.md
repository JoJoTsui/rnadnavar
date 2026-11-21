# Exact-site read evidence review specification

## Problem statement

The preliminary pileups do not distinguish two reads from one template from support on two templates or identify where the ALT was observed. Read-level context can improve review of the available lead sites.

## Solution

Add an exploratory CLI that authenticates the training split binding and selected queue, reads indexed BAM slices, and emits an exact-site review packet with reproducible aggregate read and template counts.

## User stories

1. As a curator, I want the same lead sites reviewed in source tumor, source normal, alternate tumor and alternate normal, so I can compare technical support.
2. As a reviewer, I want both mates, distinct templates, orientation, terminal support and missing depth explicit for each BAM.
3. As an operator, I want input and output hashes, BAM and index bindings and tool versions so I can reproduce the report.
4. As a study lead, I want this packet to preserve the original review state and prevent diagnostic counts from serving as a label or triggering training.

## Implementation and testing decisions

- Accept the queued TSV and prior exploratory packet receipt. Require their overlapping source fields to match exactly, including each sample alias and exact allele key. Accept only the bounded lead categories from that packet. Validate alignment paths against the original training manifests and exclude reserved sample aliases. Patient-level split validation remains at the formal admission boundary.
- Traverse existing indexed reference-aligned BAMs. Require MAPQ and stored base quality at least 20, proper primary mapped paired alignments, and exclude duplicate, QC-failed, supplementary, secondary, unmapped records. A usable base has a direct CIGAR mapping to the exact allele coordinate and is A/C/G/T. Separate missing observations from observed zero support.
- Report ALT record and template counts, ALT templates with both mates, templates with accepted ALT and conflicting non-ALT bases, ALT records within five sequenced bases of either end, ALT records on forward and reverse alignments, and ALT records from soft-clipped alignments. Reject an otherwise usable alignment with a missing query name. Use read-group plus query-name only inside the process. Publish only aggregated evidence, with no raw reads or read names.
- Bind the packet inputs and outputs and make publication fail closed to a fresh destination. Exercise the CLI against real indexed BAM fixtures with two overlapping ALT mates, a second template or conflicting mate, low-quality reads, and a missing locus. Apply it to all 23 queued sites.
- The stored base quality analysis is an exploratory geometry check. It does not reproduce BAQ, classify variants, adjudicate any label or alter workflow or model policy.

## Out of scope

Production filters, model changes, label promotion, primary calibration on a shared donor, and modifying released BAMs, indexes or truth files.
