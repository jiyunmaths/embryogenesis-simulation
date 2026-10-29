import torch
from embryo.fresh_moving_neighbors import WithdrawalGpu
from embryo.qualify_repeated_development import path_quality
from embryo.qualify_development_gpu import read
s=WithdrawalGpu.restore('output/studies/fresh-moving-neighbors-refinement/h1101_abrupt_low_refined/restart.npz')
torch.set_num_threads(1)
for _ in range(3):s.step();s.audit()
torch.cuda.synchronize()
torch.cuda.cudart().cudaProfilerStart()
for _ in range(20):
 torch.cuda.nvtx.range_push('coupled_step');s.step();torch.cuda.nvtx.range_pop()
 torch.cuda.nvtx.range_push('audit');s.audit();torch.cuda.nvtx.range_pop()
torch.cuda.synchronize();torch.cuda.cudart().cudaProfilerStop()
print('profile complete')
