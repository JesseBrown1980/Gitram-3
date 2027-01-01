import time, t_formula2 as T, jax, jax.numpy as jnp, numpy as np
from su2 import *
S=T.setup([(0,0,0,0)]); C=T.L.coarse(jax.random.PRNGKey(1),3e-9); v=jnp.zeros((3,)*4+(4,3)); z=jax.random.normal(jax.random.PRNGKey(2),(9,)*4+(4,3))*1e-4
f=lambda z: (T.parts(S,z,v,C)[1]).sum(); g=jax.jit(jax.value_and_grad(f)); t=time.time(); jax.block_until_ready(g(z)); print('compile+1',time.time()-t); t=time.time(); [jax.block_until_ready(g(z)) for _ in range(3)]; print('per step',(time.time()-t)/3)
