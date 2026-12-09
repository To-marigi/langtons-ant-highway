import time, sys
from width_block import explore
for c in range(1, 30):
    t0 = time.time()
    r, _ = explore(10, c, max_states=3_000_000)
    print(c, r['boundary_states'], r['returns'], r['rejections'], 'right', r['right_exits'], r['right_exit_labels'], 'maxvis', r['max_visits_per_segment'], 'aborted', r['aborted'], f'{time.time()-t0:.0f}s', flush=True)
    if r['aborted'] or time.time() - t0 > 400: break
