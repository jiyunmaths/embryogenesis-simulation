"""Isolated constant-adhesion benchmark; never modifies imported solver files."""
import ast,ctypes,hashlib,inspect,json,os,textwrap,time
from pathlib import Path
import numpy as np
import torch
from embryo import development_gpu as base
from embryo.fresh_moving_neighbors import WithdrawalGpu
from embryo.qualify_development_gpu import digest,read,write
from embryo.qualify_repeated_development import path_quality
OUT=Path('archive/benchmarks/2026-10-15-adhesion-fused')
SOURCE=Path('output/studies/fresh-moving-neighbors-refinement/h1101_abrupt_low_refined/restart.npz')
GPU='GPU-58eb27b5-82c6-5b40-14bc-0c962bede594'

LIB=ctypes.CDLL(str((OUT/'attraction.so').resolve()))
LIB.attraction.argtypes=[ctypes.c_void_p,ctypes.c_void_p,ctypes.c_long,ctypes.c_double,ctypes.c_void_p,ctypes.c_int]
LIB.attraction.restype=ctypes.c_int

def attraction_sum(shell,adhesion):
    if shell.shape[0]!=16 or shell.dtype!=torch.float64 or not shell.is_cuda or not shell.is_contiguous():raise ValueError('16 float64 contiguous cell fields required')
    out=torch.empty_like(shell)
    code=LIB.attraction(shell.data_ptr(),out.data_ptr(),shell[0].numel(),adhesion,torch.cuda.current_stream(shell.device).cuda_stream,shell.device.index)
    if code:raise RuntimeError('CUDA attraction error '+str(code))
    return out

# Copy the original step transparently, replacing exactly one expression.
original=textwrap.dedent(inspect.getsource(base.DevelopmentGpu.step))
needle='attraction=(adhesion@self.shell2.flatten(1)).reshape(self.phi.shape)'
if original.count(needle)!=1:raise ValueError('Unexpected baseline source')
modified=original.replace(needle,"attraction=attraction_sum(self.shell2,c.adhesion)")
namespace=dict(base.__dict__,attraction_sum=attraction_sum)
exec(compile(modified,'<isolated-adhesion-step>','exec'),namespace)
class Candidate(WithdrawalGpu):
    def step(self):
        if self.config.feedback and self.config.fate_adhesion!=0:raise ValueError('Only constant adhesion qualified for this candidate')
        return namespace['step'](self)

def checked_step(sim):
    sim.step()
    a=sim.audit()
    if not path_quality(a,LIMITS):raise FloatingPointError('Physical audit failed')
    u=torch.stack((sim.activator,sim.inhibitor))
    if not bool(torch.isfinite(u).all() & (u>0).all()):raise FloatingPointError('Chemistry invalid')
    if sim.host.divisions or len(sim.ids)!=16 or not torch.equal(sim.target,sim._fixed_target):raise ValueError('Development changed')

def timing(fun,count):
    torch.cuda.synchronize();wall=time.perf_counter();a=torch.cuda.Event(enable_timing=True);b=torch.cuda.Event(enable_timing=True)
    a.record()
    for _ in range(count):fun()
    b.record();b.synchronize()
    return dict(wall_ms_per_call=1000*(time.perf_counter()-wall)/count,gpu_ms_per_call=a.elapsed_time(b)/count)

def compare(a,b):
    with torch.inference_mode():
        u=torch.stack((a.activator,a.inhibitor));v=torch.stack((b.activator,b.inhibitor))
        d,e=a.matrices()[1],b.matrices()[1]
        errors=dict(phase_abs=float((a.phi-b.phi).abs().max()),effective_phase_abs=float((a.phi.double()+a.phase_carry-b.phi.double()-b.phase_carry).abs().max()),
           chemical_log=float(torch.log(u/v).abs().max()),chemical_correction_abs=float((a.chemical_correction-b.chemical_correction).abs().max()),
           polarity_abs=float((a.polarity-b.polarity).abs().max()),volume_relative=float((a.geometry[:,0]/b.geometry[:,0]-1).abs().max()),
           transport_relative=float(torch.linalg.vector_norm(d-e)/torch.linalg.vector_norm(e)))
    check=errors['phase_abs']<=2e-5 and errors['effective_phase_abs']<=2e-5 and all(errors[k]<=1e-5 for k in ['chemical_log','polarity_abs','volume_relative','transport_relative'])
    if not check:raise FloatingPointError('Candidate disagreement '+str(errors))
    return errors

if __name__=='__main__':
    if (OUT/'report.json').exists():raise FileExistsError('Never overwrite benchmark evidence')
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=GPU:raise ValueError('Wrong GPU')
    torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False
    parent=read('output/studies/fresh-moving-neighbors-long/protocol.json');LIMITS=parent['physical_limits']
    # Read-only source is a checkpoint reviewed in the refinement assay.
    review=read('archive/study-reviews/2026-10-15-fresh-moving-neighbors-refinement/review.json')
    if digest(SOURCE)!=review['evidence_sha256'][str(SOURCE.resolve())]:raise ValueError('Unreviewed source')
    pins={str(p):digest(p) for p in [Path('embryo/development_gpu.py'),Path('embryo/fresh_moving_neighbors.py'),Path('embryo/compensated_chemistry.py'),Path('embryo/gpu_backend.py'),OUT/'attraction.cu',OUT/'attraction.so',SOURCE]}
    write(OUT/'protocol.json',dict(source=str(SOURCE),pins=pins,gpu_uuid=GPU,steps=200,repetitions=3,warmup_steps=5,
          scope='Constant adhesion, real 16-cell 120-cubed checkpoint at abrupt-transition elapsed 3, separate display GPU. No production solver mutation.'))
    (OUT/'baseline_step.py.txt').write_text(original);(OUT/'candidate_step.py.txt').write_text(modified)
    began=time.perf_counter();sim=WithdrawalGpu.restore(SOURCE)
    shell=sim.shell2;A=sim.config.adhesion
    matrix=torch.full((16,16),A,dtype=torch.float64,device=shell.device);matrix.fill_diagonal_(0)
    dense=lambda:(matrix@shell.flatten(1)).reshape(shell.shape)
    factored=lambda:attraction_sum(shell,A)
    with torch.inference_mode():
        x,y=dense(),factored();error=float((x-y).abs().max());scaled=error/max(float(x.abs().max()),1e-300)
        if scaled>1e-12:raise FloatingPointError('Attraction algebra error')
        del x,y
        for _ in range(5):dense();factored()
        micro=[]
        for i in range(7):
            values={}
            for name in (['dense','sum'] if i%2==0 else ['sum','dense']):values[name]=timing(dense if name=='dense' else factored,30)
            micro.append(values)
    write(OUT/'micro.json',dict(samples=micro,max_abs_error=error,max_scaled_error=scaled))
    print('micro',micro,flush=True)
    # Fixed-state component timings; diagnostic, not an additive time budget.
    delta=sim.matrices()[1];u=torch.stack((sim.activator,sim.inhibitor));e=sim.chemical_correction
    functions=dict(contact_transport=sim.matrices,geometry_refresh=sim.refresh,audit=sim.audit,
                   chemistry=lambda:base.chemical.TorchStepper(delta,sim.config.dt,sim.config.signal_beta,sim.config.signal_da,sim.config.signal_dh)(u,e))
    components={}
    for name,fun in functions.items():
        for _ in range(3):fun()
        components[name]=[timing(fun,20) for _ in range(3)]
    write(OUT/'components.json',components);print('components',components,flush=True)
    del functions,fun,delta,u,e,shell,sim,matrix;torch.cuda.empty_cache()
    trials=[]
    for repeat in range(3):
        a=WithdrawalGpu.restore(SOURCE);b=Candidate.restore(SOURCE)
        a._fixed_target=a.target.clone();b._fixed_target=b.target.clone()
        for _ in range(5):checked_step(a);checked_step(b)
        before=compare(a,b);samples={}
        for name,sim in ([('baseline',a),('candidate',b)] if repeat%2==0 else [('candidate',b),('baseline',a)]):
            samples[name]=timing(lambda:checked_step(sim),200)
        errors=compare(a,b)
        trial=dict(repeat=repeat,samples=samples,before_errors=before,endpoint_errors=errors,baseline_audit=a.audit(),candidate_audit=b.audit(),final_time=a.time)
        trials.append(trial);write(OUT/'trials.json',trials);print('trial',trial,flush=True)
        del a,b,sim;torch.cuda.empty_cache()
    for file,h in pins.items():
        if digest(file)!=h:raise ValueError('Source changed '+file)
    micro_base=float(np.median([x['dense']['gpu_ms_per_call'] for x in micro]));micro_candidate=float(np.median([x['sum']['gpu_ms_per_call'] for x in micro]))
    full_base=float(np.median([x['samples']['baseline']['wall_ms_per_call'] for x in trials]));full_candidate=float(np.median([x['samples']['candidate']['wall_ms_per_call'] for x in trials]))
    report=dict(passed=True,device=torch.cuda.get_device_name(),gpu_uuid=GPU,micro_baseline_ms=micro_base,micro_candidate_ms=micro_candidate,
       components=components,micro_speedup=micro_base/micro_candidate,step_baseline_ms=full_base,step_candidate_ms=full_candidate,step_speedup=full_base/full_candidate,
       micro_max_abs_error=error,micro_max_scaled_error=scaled,trials=trials,seconds=time.perf_counter()-began,
       source_sha256=pins,benchmark_sha256=digest(__file__),production_changed=False,
       limitations='One checkpoint, short continuations, constant adhesion only, different GPU from production and display load may vary. Timing excludes restoration, reporting and checkpoint writes. Not scientific qualification or a measured full-study speedup.')
    write(OUT/'report.json',report);print('RESULT',json.dumps(report),flush=True)
