import json,sys
def bal(c,p):
    c%=p
    return c-p if c>p//2 else c
def poly(a,p):
    if not any(x%p for x in a): return '0'
    s=''
    for i,c in enumerate(a):
        c=bal(c,p)
        if c==0: continue
        mon = '' if i==0 else ('x' if i==1 else 'x^{%d}'%i)
        if i==0: term=str(abs(c))
        else: term=(str(abs(c)) if abs(c)!=1 else '')+mon
        sgn='-' if c<0 else '+'
        if s=='' : s=('-' if c<0 else '')+term
        else: s+=sgn+term
    return s
def let(l,p): return '(%d,%d)'%(bal(l[0],p),bal(l[1],p))
def tables(cert,label,caption):
    p=cert['p']; b=cert['b']
    names=sorted(cert['states'],key=lambda s:int(s[1:]))
    ren={n:'S_{%d}'%i for i,n in enumerate(names)}
    out=[]
    out.append('\\begin{center}\\footnotesize\\renewcommand{\\arraystretch}{1.12}')
    out.append('\\begin{tabular}{l|l|l}')
    out.append('state & $a$\\quad$b$ & $c$\\quad$d$\\\\ \\hline')
    for n in names:
        a,bb,c,d=cert['states'][n]
        out.append('$%s$ & $%s$,\\ \\ $%s$ & $%s$,\\ \\ $%s$\\\\'%(ren[n],poly(a,p),poly(bb,p),poly(c,p),poly(d,p)))
    out.append('\\end{tabular}\\end{center}')
    out.append('\\begin{center}\\footnotesize\\renewcommand{\\arraystretch}{1.12}')
    out.append('\\begin{tabular}{l|l|l|l|l}')
    out.append('$S$ & $\\ell$ & $\\nu$ & $\\varphi$ & $\\omega$\\\\ \\hline')
    for q in cert['pairs']:
        out.append('$%s$ & $%s$ & $%s$ & $%s$ & $%s$\\\\'%(ren[q['state']],let(q['letter'],p),ren[q['next']],ren[q['F']],''.join(let(w,p) for w in q['word'])))
    out.append('\\end{tabular}\\end{center}')
    base=' '.join('$%s$'%let(l,p) for l in cert['initial_letters'])
    return '\n'.join(out), ren[cert['M1']], base
if __name__=='__main__':
    c=json.load(open(sys.argv[1]))
    t,m1,base=tables(c,'','')
    print(t); print('M1',m1,'base letters',base,'m',c['m'])
