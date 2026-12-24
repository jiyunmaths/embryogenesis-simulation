"""Wrapper that runs the v2 loop-state remesh runner under a separate protocol file.

benchmarks/centroid_remesh_release_v2.py is pinned by the registered
centroid-remesh-release-v2-corrected study and must not be edited. This wrapper
only points the unchanged v2 runner at docs/centroid_remesh_release_v3_protocol.json,
which lists different cases. The runner logic, including its refusal checks,
is identical.
"""
import benchmarks.centroid_remesh_release_v2 as v2

v2.PROTOCOL = v2.base_run.ROOT/'docs/centroid_remesh_release_v3_protocol.json'

if __name__ == '__main__':
    v2.main()
