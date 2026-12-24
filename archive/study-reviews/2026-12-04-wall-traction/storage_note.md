# Memory protection for the last registered mesh

The factor-6 in-memory solve peaked at 6.8 GiB. The factor-10 mesh has 148,476 tetrahedra. If the serial in-memory forecast crosses the 32 GiB ceiling, use the same operator with MUMPS factors stored on disk only after reproducing the factor-4 forces to 1e-6 relative on every patch. Keep the original memory ceiling and a 35% available-memory reserve. Use the project data drive if the system drive would be left with less than 8 GiB free. This control changes factor storage only. It never changes the patch, mesh factor or acceptance rule.

The primary process returned SIGTERM before it saved factor 8. The cause was not recorded. The matched disk-storage control reproduced the factor-4 forces to 3.1e-9 relative. Recover any completed output first, then use this storage mode on the unchanged factors 8 and 10 one at a time if their results are missing. Apply the same resource checks to each.
