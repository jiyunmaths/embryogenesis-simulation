# Qualification review corrections

The original qualification outputs and protocol remain unchanged.

1. The saved independent concentration reference explicitly divides an event's
   amount by the new capacity and multiplies it back when saving. A bitwise
   equality assertion against the pre-conversion amount failed by 2.78e-17.
   The audit now reconstructs that exact conversion and requires bitwise equality
   to it; the physical event-budget gate stays at 1e-10. No simulation or
   scientific tolerance changed.
2. Inspection found that the original analytical-reference integrations used
   the explicit matrix generator rather than calling the amount kernel. Those
   files are valid references but alone do not cover kernel execution. The
   separately registered `kernel_reference_check` supplement calls the kernel
   and its Jacobian on exactly the same four problems, with unchanged initial
   conditions, solvers, tolerances and error/conservation gates. All four pass.
   The final independent audit includes the supplement's source/input hashes
   and all new saved paths. No original result was overwritten or requalified
   by relaxing a criterion.

These corrections concern validation coverage and floating-point representation;
they add no developmental histories or biological outcomes.
