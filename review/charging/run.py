"""Appendix A.2 supplemental sensitivity. Run 'python3 -B review/charging/run.py' from the project root."""
from pathlib import Path
import json
import sys
from dataclasses import asdict
import numpy as np
HERE=Path(__file__).resolve().parent
NUMERICS=HERE.parents[1]/'numerics'
sys.path.insert(0,str(NUMERICS))
import solver

def main():
    p=solver.Params(charging=(0.179363,0.5))
    run=solver.simulate(p,n=320,tend=0.8)
    report=solver.summary(run)
    report['parameters']=asdict(p)
    assert report['minimum_of_all_seven_saturations'] >= 0
    assert max(report['max_species_balance_error']) < 1e-11
    np.testing.assert_allclose(run['final'][1],np.broadcast_to(np.array(p.cap)[:,None],(2,320)),rtol=0,atol=1e-12)
    check=json.loads((NUMERICS/'summary.json').read_text())
    early=[r['dynamic_samples']['0.03']['retained'][0] for r in
            [report, check['charging_slow'], check['multistage'], check['charging_fast']]]
    assert np.all(np.diff(early)>0)
    report['t_003_deposits_by_chi1']=dict(zip(['0.179363','0.25','0.5','1.0'],early))
    solver.ROOT=HERE
    solver.save('chi_0179363',run)
    (HERE/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('Integrated type-1 deposits at t*=0.03:',report['t_003_deposits_by_chi1'])
    print('Final deposits:',report['retained_final'],'Max species residuals:',report['max_species_balance_error'])

if __name__=='__main__':main()
