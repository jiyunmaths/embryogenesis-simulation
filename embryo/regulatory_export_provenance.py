"""Exact historical provenance for CPU-only whole-generation snapshot export.

The two complete records were collected from the original backend provenance()
functions, before changing the exporter, at repository HEAD c675555. They were
checked against the four accepted history-1203 checkpoints and their previously
frozen 32/64-cell snapshots (fine and refined clocks). The spatial binary already
existed in the cache; no compilation or numerical step was performed.

These are an explicit allowlist of historical checkpoint producers, not a claim
that the current checkout reproduces those GPU backends. A CPU snapshot export
neither restores mechanics nor executes that binary. All nested source hashes,
binary hash, compiler flags, adapter hashes and scope strings remain mandatory.
Unknown or modified producer records require a separately reviewed registry
update; checkpoint-supplied hashes cannot register themselves. This module uses
only the standard library and never imports or compiles GPU code.
"""
from copy import deepcopy
import hashlib
import json


_LEGACY = {'backend': 'whole-generation-regulatory-v1',
 'fresh': {'backend': 'fresh-regulatory-development-v1',
           'spatial': {'backend': 'optimized-mature-withdrawal-v1',
                       'sources': {'optimized_mature_gpu.py': 'de14f73fe3dd65c5703d07523053b3d6d83959747070bf7818543869c3cabe14',
                                   'gpu_optimized_mature.cu': '17e2f5dc0503ba6659043f0fec13266fc391251e5c823dc6e8128863ff1dac41',
                                   'gpu_precision_kernels.cu': 'e936ef8580bc403ff2d7e54dc9fce74fd58362f16b826e0dc4f135380dfe5874',
                                   'gpu_kernels.cu': '33c1d3f557919c46bac061542d460fc107fd14e26600f0ab9cea4dd64ecc16cf',
                                   'cuda_spatial_bench.cu': '0e6f0560bbb21b3a5d492c53c72ec1eae73acc635c06238f727603b00027d8ed',
                                   'cuda_mechanics.cu': '6430d26b3959187581420dce1c44922ebfcabeeced1bbeb257f6cc5058cf952d',
                                   'development_gpu.py': '8c8713987e669a340985a6ecf5c62e8611c76259c9be9d1929aabb13c04dca62',
                                   'fresh_moving_neighbors.py': '58cfe0ba8c993477c2af3199f4b8b496f0da034b254a84e41a048f4c33fc7668',
                                   'compensated_chemistry.py': '2cd3bfa3fc1ea9e880280e9690aa3b2abe893eda4787a59fc766965887ed9d11',
                                   'compensated_moving.py': 'f2dd90cc3c9a93364011482367c86558c1a930e093839fab2f5dee65e27495d2',
                                   'gpu_backend.py': 'c96694455939db05026eae0c731c55f4a27cf4452f260b7fda5b7229e288d8b4'},
                       'binary_sha256': 'bb77a7e084c0ba088d7a9181d441f63098cf76f2de7c89f055b609bcc537af57',
                       'flags': ['-O3',
                                 '-std=c++17',
                                 '-arch=sm_61',
                                 '--fmad=false',
                                 '--ftz=false',
                                 '--prec-div=true',
                                 '--prec-sqrt=true',
                                 '-ccbin',
                                 '/usr/bin/g++-12',
                                 '-shared',
                                 '-Xcompiler',
                                 '-fPIC']},
           'files': {'fresh_regulatory_gpu.py': 'a3068d600a73cd50cb93b0cb9c6b4780f13c9b894852ba7d9ac5567ea55edb0c',
                     'regulatory_torch.py': '310cf6fb2b332446f1deb2e7e00a62612323200fd40a83479d872a67aabb99cd',
                     'regulatory_checkpoint.py': 'b14289dc5cf5ec7d8a65c7e472d078e33eaabd23a27a39d9b29f461bc2b5e8bc',
                     'regulatory_feedback_gpu.py': '7e4ad5b17eca54d8699e14a9571ffffb9471e1f797f6d25f891d73226d3dc850',
                     'regulatory_online_gpu.py': 'c1fe7a8ab58c9f397c4a427647eed4e6974da9b6dd0c804199a60275b293af35',
                     'geometry_recording.py': '1b006407359b6d859aa5c618ba1e16eed509f2973909bfb3168b474912bd4eaf',
                     'inheritance_gpu.py': '6d3b3635c1a9a7d08028307dd8ff47520bc0b8d2b57e6141a0a811847620065e',
                     'development_gpu.py': '8c8713987e669a340985a6ecf5c62e8611c76259c9be9d1929aabb13c04dca62',
                     'gpu_development_kernels.cu': 'afb406b026f3c106b8cd375fa18e72896284c0f0aebbfedb3455967f4e8f2f8b'}},
 'adapter_sha256': 'fbfc4bb0403aedef5ac91b4183c52a9fc0ad3fab154835193edb709dfd37ccc5',
 'scope': '32-to-64 one additional asynchronous generation; unchanged physical equations'}

_MEMORY = {'backend': 'whole-generation-regulatory-memory-v2',
 'parent': None,
 'adapter_sha256': '0aa03fae2a5cf68fc9e9ee36d40258db4019269baa5983778c35024f784b09d4',
 'scope': 'Workspace lifetimes only; unchanged update and birth arithmetic'}
_MEMORY["parent"] = _LEGACY

_REGISTRY = {_LEGACY['backend']: _LEGACY, _MEMORY['backend']: _MEMORY}


def expected_export_provenance(backend):
    """Return an independent copy of one complete, registered producer record."""
    if not isinstance(backend, str) or backend not in _REGISTRY:
        raise ValueError('Explicit complete source backend/provenance required')
    return deepcopy(_REGISTRY[backend])


def validate_export_provenance(backend, record):
    """Require the same full dictionary equality as the original exporter."""
    if record != expected_export_provenance(backend):
        raise ValueError('Explicit complete source backend/provenance required')


def registry_sha256():
    """Stable fingerprint of both complete records, for export audit manifests."""
    value = json.dumps(_REGISTRY, sort_keys=True, separators=(',', ':'), allow_nan=False)
    return hashlib.sha256(value.encode()).hexdigest()
