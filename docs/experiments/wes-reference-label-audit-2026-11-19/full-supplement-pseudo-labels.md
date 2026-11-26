# Complete experimental pseudo-labels for the Seq2Neo supplement

## Population and target precedence

The input population is the verified fit-only GRCh38 stage of 3,821,392 exact alleles across 44 canonical Seq2Neo sample groups. The candidate freeze defines one exact normalized allele per linked sample group and excludes the frozen training alleles and held-out groups and chromosomes. The release retains the three-class vocabulary and stores the preceding workflow decision and its abstention reason on each row.

| Priority | Evidence source | Target rule | Candidates |
| --- | --- | --- | ---: |
| 1 | Retained weak pilot | Keep the existing exact Germline, Reference, or Somatic weak target, including the archived Somatic precedence. | 22,161 |
| 2 | Exact native caller output | Use native DeepSomatic GERMLINE as Germline and RefCall as Reference. These are caller-only pseudo-labels for the previously unresolved rows. | 2,866,832 |
| 3 | Frozen EvoSomatic teacher | Feed staged alignment, candidate statistics and pileup tensors for candidates without an eligible native class to the original three-class model. Store its raw logits and maximum uncalibrated softmax. Use argmax in the published class order Reference, Germline, Somatic, with the first class breaking an exact tie. | 932,399 |

The construction uses existing DNA and RNA tensors without rereading BAMs. Native calls and model-derived pseudo-labels can reflect the same sequencing or pathway biases. The teacher has previously seen data from release donors, and its predictions are derived evidence. Independent Seq2Neo biological confirmation was unavailable. The full assignment is an explicitly opted-in experimental stress test. An absent caller label delegates the decision to the model and never directly maps to Reference.

Every output must reconcile to the pinned candidate manifest, staged VCF allele keys and stage receipt. Teacher rows reconcile exactly by sample, chromosome, position, REF, and ALT; missing or duplicate results fail publication. The attachment VCFs keep the standard class FILTER, with INFO fields for the pseudo-label method and source. The companion Parquet ledger retains the previous decision, source, logits and confidence for audit and dosing. Keep the experimental receipt with any attachment or derived training run, since the existing loader reads the three-class FILTER as a target.

## Scientific use and reporting

Weak supervision has precedent in somatic calling. Computer-vision self-training similarly generates broad teacher predictions, and confidence masking can reduce the effect of ambiguous targets. For this experiment, full label assignment and training exposure are distinct decisions. Compare the frozen base, the stronger weak pilot, and the broad pseudo-label addition under the same training budget and prespecified recall floor. Stratify by source, donor, SNV, deletion and insertion. Include a confidence-masked or confidence-weighted sensitivity arm for teacher rows and preserve the base positive exposure. A high softmax measures model preference and is not a calibrated probability of biological truth. The current SEQC2 benchmarks have prior development exposure, so measured FP improvements there should be reported as comparative performance in that setting. [VarNet](https://www.nature.com/articles/s41467-022-31765-8) [Noisy Student](https://openaccess.thecvf.com/content_CVPR_2020/html/Xie_Self-Training_With_Noisy_Student_Improves_ImageNet_Classification_CVPR_2020_paper.html) [FixMatch](https://papers.nips.cc/paper/2020/hash/06964dce9addb1c5cb5d6e3d9838f733-Abstract.html)

## Verified output

| Pseudo-target | SNVs | Deletions | Insertions | Total |
| --- | ---: | ---: | ---: | ---: |
| Reference | 1,381,873 | 687,145 | 231,538 | 2,300,556 |
| Germline | 694,118 | 386,126 | 329,769 | 1,410,013 |
| Somatic | 52,905 | 45,136 | 12,782 | 110,823 |

All 44 groups and 3,821,392 targets reconciled. There are zero missing targets and zero sites on held-out chromosomes. Of the 932,399 teacher-assigned rows, 79,586 have maximum softmax below 0.90. The teacher supplied 110,814 Somatic pseudo-labels, in addition to the nine retained archived weak Somatic targets. This class expansion makes dose and confidence sensitivity especially important before model comparison.

The frozen teacher was `phase3_v3_best_s152131.pt` (SHA-256 `b20acafdcc50ff7fb9d376baf2cc91cc6c4eadb4423059fb06a975eed5a921dd`), using EvoSomatic `3aa8643c`, PyTorch 2.5.1 with CUDA 12.4 and FP32 batches of 32. The staged decoder matched the archived model adapter for eight real rows. A 512-row precision trial preserved all argmax decisions but shifted some logits, so production retained FP32. Local inference and two shared A40 jobs supplied the scores. Both remote jobs succeeded with exit code zero. The optimized EvoSomatic sample-manifest parser accepted all 44 groups.

Publication receipt SHA-256 `934345e7d3aec0cce188027185166299cb6ac1086226a51132a06ee2cc6209be`. Attachment manifest SHA-256 `c8b935471fed9dcbd07ce049ebe52ecb544d417940a6dedc78aab1dd9fcc6393`.
