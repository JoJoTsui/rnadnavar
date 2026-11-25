# 01 — Replay the five-sample feasibility inventory

**What to build**

Replay the frozen v3.5 screen and join the existing production candidate
streams to exact sample-allele keys. Produce a reviewable inventory.

**Blocked by**

None.

**Status**

ready-for-agent

## Acceptance criteria

- [ ] Bind the five trial samples, training split, GRCh38 reference, policy,
  and input hashes. Verify the declared sample and allele namespaces.
- [ ] Reproduce 89,702 screened rows and 3,859 exact candidate matches with
  two tumor ALT reads in both evidence sources, including 214 below DP 20.
- [ ] Provide per-sample, project and depth counts for exact matches, ALT
  discordance and known misses. Preserve unknown membership for 4060/4072.
- [ ] Publish canonical keys and summary counts with a reconciliation receipt
  in a fresh output root. Test alternate alleles at the same position and
  missing candidate streams.
