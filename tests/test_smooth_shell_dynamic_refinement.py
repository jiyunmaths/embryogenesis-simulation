import numpy as np
from benchmarks.smooth_shell_dynamic_refinement import Shell,convex,mesh,metrics
from embryo.vertex_doublet import triangle_areas_gradients,signed_volume_gradient
from embryo.rim_force_balance import constrained_force,topology


def test_shell_kernels_match_production_and_projected_force():
 x,f,_=mesh(2);m=Shell(x,f)
 a,g=triangle_areas_gradients(x,f);v,vg=signed_volume_gradient(x,f)
 energy,gg=m.energy_gradient(x); vv,gv=m.volumes_and_gradients(x)
 np.testing.assert_allclose(energy,a.sum(),rtol=1e-13)
 np.testing.assert_allclose(gg,g,atol=1e-14)
 np.testing.assert_allclose(vv,[v],rtol=1e-13)
 np.testing.assert_allclose(gv[0],vg,atol=1e-14)
 ref=constrained_force(x,[f],topology([f]),1.,1.)
 velocity,info=m.velocity(x)
 np.testing.assert_allclose(m.metric_weights(x),ref['masses'],atol=1e-14)
 np.testing.assert_allclose(velocity,-.05*ref['residual']/ref['masses'][:,None],atol=1e-14)
 assert abs(info['maximum_volume_rate'])<1e-12


def test_volume_matching_projection_and_step_budget():
 for level,n in ((2,162),(3,642)):
  x,f,_=mesh(level);m=Shell(x,f)
  assert len(x)==n and convex(x,f)
  np.testing.assert_allclose(m.target_volumes,[4*np.pi/3],rtol=1e-13)
  y,r=m.step(x,1/8192)
  assert r['maximum_volume_relative_error']<1e-10
  assert r['energy_after']<r['energy_before']
  assert r['energy_budget_defect']<=r['energy_budget_tolerance']
  assert convex(y,f)


def test_exact_surface_quadrupole_invariant_under_scale():
 x,f,_=mesh(2);a=metrics(x,f);b=metrics(5*x,f)
 np.testing.assert_allclose(a['quadrupole'],b['quadrupole'],atol=2e-15)
 np.testing.assert_allclose(b['area'],25*a['area'],rtol=1e-14)
 np.testing.assert_allclose(np.trace(a['quadrupole']),1.,atol=1e-14)
