# Design

Fit only the existing zero-initialized site projection in two arms.
The matched read-count arm retains usable reads, ALT reads and
availability. The exact arm also receives ALT fragment count,
concordant ALT mates and mixed ALT templates. Both receive exactly
the same DNA inputs, weak targets and 20 full-batch SGD updates at
learning rate 0.001. All other weights remain fixed.

Each donor gets equal total weight. Equalize classes within donor,
then weight each source allele equally within its donor and class
and give each of its geometry views half that weight. Before fitting,
verify all four class-by-geometry cells for each matched pair and
zero overlap of fit donors or alleles with the held cohort and zero
exact fit-allele overlap with protected SEQC2. Require neutral
bitwise parity and a finite fit objective.

Evaluate the frozen, read-count and exact heads at fixed argmax on
the 38-view held cohort and 129 protected LL/IL views. Advance only
if the exact arm reduces held Germline Somatic miscalls relative
to both frozen and read-only controls without a paired Somatic loss
in either held panel. This gate is for technical pilot retention,
with SEQC2 evaluation-only. Run no FD or HG008.
