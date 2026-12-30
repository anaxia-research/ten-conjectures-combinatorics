import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dsq import run
run('point',[0],[])
run('arc',[0,1],[(0,1)])
run('circle',[0,1,2],[(0,1),(1,2),(2,0)])
