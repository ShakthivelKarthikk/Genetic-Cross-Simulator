"""Tests for index.html.  Run:
pip install playwright && playwright install chromium && python test_app.py"""
import pathlib, sys
from playwright.sync_api import sync_playwright

URL = (pathlib.Path(__file__).parent / 'index.html').resolve().as_uri()
# independent brute-force count of every cross mode, plus chi-squared edge cases
BRUTE = r"""() => {
let n=0,bad=0;const fail=m=>{bad++;if(bad<6)console.log('FAIL',m)};
const up=a=>a===a.toUpperCase(),prod=ls=>ls.reduce((o,l)=>o.flatMap(g=>l.map(a=>[...g,a])),[[]]);
function ref(A,B,geno,ph){const g={},p={};for(const [a,x] of A)for(const [b,y] of B){const k=geno(a,b),q=ph(a,b);g[k]=(g[k]||0)+x*y;p[q]=(p[q]||0)+x*y}return {g,p}}
function cmp(c,s1,s2,r){n++;const o=run(c,s1,s2),cells=o.cells.flat(),sum=a=>a.reduce((x,y)=>x+y,0);
  const P=[...o.ph.values()],ok=(a,b)=>Math.abs(a-b)<1e-9;
  if(sum(cells.map(x=>x.w))!==o.T||sum(P.map(e=>e.n))!==o.T||sum([...o.gt.values()])!==o.T) return fail('totals '+s1+' '+s2);
  if(P.length!==Object.keys(r.p).length||!P.every(e=>ok(e.n/o.T,r.p[e.name]))) return fail(c.mode+' pheno '+s1+' x '+s2);
  const a=[...o.gt.values()].map(v=>v/o.T).sort(),b=Object.values(r.g).sort();
  if(a.length!==b.length||!a.every((v,i)=>ok(v,b[i]))) fail(c.mode+' geno '+s1+' x '+s2)}
const even=l=>l.map(g=>[g,1/l.length]);
const G=[{l:'A',d:'d1',r:'r1'},{l:'B',d:'d2',r:'r2'}],base={G,al:[],sym:'',both:'',names:[],R:0,sex:false};
const loc=l=>[[l,l],[l,l.toLowerCase()],[l.toLowerCase(),l.toLowerCase()]];
function loci(mode,sex,names){
  const k=mode==='mono'?1:2,au=[loc('A'),loc('B')].slice(0,k);
  const fem=sex?prod([loc('A'),...au.slice(1)]):prod(au),mal=sex?prod([[['A','Y'],['a','Y']],...au.slice(1)]):fem;
  const str=p=>p.map((l,i)=>sex&&!i?'X'+l[0]+(l[1]==='Y'?'Y':'X'+l[1]):l.join('')).join('');
  const ph=(a,b)=>{const t=a.map((x,i)=>[x,b[i]].filter(y=>y!=='Y'));const d=t.map(l=>l.some(up));
    if(mode==='epi') return names[(d[0]?0:2)+(d[1]?0:1)];
    return (sex?(t[0].length<2?'male, ':'female, '):'')+d.map((v,i)=>v?G[i].d:G[i].r).join(', ')};
  const geno=(a,b)=>a.map((x,i)=>[x,b[i]].sort().join('')).join(' ');
  for(const f of fem)for(const m of mal){const c={...base,mode,sex,names},A=even(prod(f)),B=even(prod(m));
    cmp(c,str(f),str(m),ref(A,B,geno,ph));if(sex)cmp(c,str(m),str(f),ref(B,A,geno,ph))}
}
for(const m of ['mono','di']){loci(m,false);loci(m,true)}
for(const e of [['b','n','a','a'],['w','w','y','g'],['p','w','w','w'],['c','c','c','w'],['w','w','c','w']]) loci('epi',false,e);
for(const [mode,al,both] of [['co',[['R','red',2],['W','white',2]],'roan'],['multi',[['A','gA',2],['B','gB',2],['o','gO',1]],'gAB']])for(const sex of [false,true]){
  const c={...base,mode,sex,sym:'I',both,al:al.map(([s,p,lv])=>({s,p,lv}))},ids=al.map((_,i)=>i);
  const fem=ids.flatMap(i=>ids.filter(j=>j>=i).map(j=>[i,j])),mal=sex?ids.map(i=>[i,'Y']):fem;
  const str=p=>p.map(i=>i==='Y'?'Y':al[i][0]).join('/');
  const ph=(a,b)=>{const t=[a,b].filter(x=>x!=='Y'),top=Math.max(...t.map(i=>al[i][2])),e=[...new Set(t.filter(i=>al[i][2]===top))].sort();
    return (sex?(t.length<2?'male, ':'female, '):'')+(e.length<2?al[e[0]][1]:both)};
  for(const f of fem)for(const m of mal)cmp(c,str(f),str(m),ref(even(f),even(m),(a,b)=>[a,b].sort().join(),ph));
}
const H=['AB','Ab','aB','ab'];
for(const r of [0,1,10,17,33.3,50])for(const a of H)for(const b of H)for(const x of H)for(const y of H){
  const gam=(p,q)=>[[p,(100-r)/200],[q,(100-r)/200],[p[0]+q[1],r/200],[q[0]+p[1],r/200]].filter(g=>g[1]);
  cmp({...base,mode:'link',R:Math.round(r*10)},a+'/'+b,x+'/'+y,ref(gam(a,b),gam(x,y),(u,v)=>[u,v].sort().join(),(u,v)=>[0,1].map(i=>up(u[i])||up(v[i])?G[i].d:G[i].r).join(', ')));
}
let m=0,cb=0;const t=(l,v)=>{m++;if(!v){cb++;console.log('CHI FAIL',l)}};
const q=chiTest(['315','108','101','32'],['9','3','3','1'],'ratio');t('mendel',Math.abs(q.x-.470)<.001&&q.df===3&&!q.reject);
t('exact',chiTest(['90','30','30','10'],['90','30','30','10'],'count').x===0);
t('reject',chiTest(['70','30'],['1','1'],'ratio').reject);
t('zero obs ok',chiTest(['0','20'],['1','1'],'ratio').x===20);
t('small warn',chiTest(['3','1'],['3','1'],'ratio').small);
for(const [o,e,k] of [[['0','0'],['1','1']],[['1.5','2'],['1','1']],[['-1','2'],['1','1']],[['','2'],['1','1']],[['1','2'],['0','1']],[['5'],['1']],[Array(12).fill('1'),Array(12).fill('1')],[['10','10'],['5','5'],'count']]){
  let ok=false;try{chiTest(o,e,k||'ratio')}catch(x){ok=typeof x==='string'}t('reject '+o,ok)}

return [n,bad,m,cb];
}"""
fails = []
def check(name, ok):
    print('PASS' if ok else 'FAIL', name)
    if not ok: fails.append(name)

with sync_playwright() as p:
    browser = p.chromium.launch()
    g = browser.new_page()
    errors = []
    g.on('pageerror', lambda e: errors.append(str(e)))
    g.goto(URL)
    n, bad, m, cb = g.evaluate(BRUTE)
    check(f'{n} crosses match brute force', bad == 0)
    check(f'{m} chi-squared cases', cb == 0)

    def cross(mode, a, b, sex='0', preset=None):
        g.select_option('#mode', mode)
        if g.is_enabled('#sex'): g.select_option('#sex', sex)
        if preset: g.select_option('select[data-k=pre]', index=preset)
        g.fill('#p0', a); g.fill('#p1', b)
        return g.inner_text('.ratio')

    # step 7: values AND conventional order
    for args, want in [
        (('mono','Tt','Tt'), '3 : 1'), (('mono','Tt','tt'), '1 : 1'),
        (('di','TtPp','TtPp'), '9 : 3 : 3 : 1'), (('di','TtPp','ttpp'), '1 : 1 : 1 : 1'),
        (('mono','XBXb','XBY','1'), '2 : 1 : 1'), (('mono','XbXb','XBY','1'), '1 : 1'),
        (('mono','XBXb','XbY','1'), '1 : 1 : 1 : 1'),
        (('co','R/W','R/W'), '1 : 2 : 1'), (('multi','A/B','A/B'), '1 : 2 : 1'),
        (('multi','A/o','B/o'), '1 : 1 : 1 : 1'),
        (('link','GN/gn','gn/gn'), '1 : 1'), (('link','GN/gn','GN/gn'), '3 : 1')]:
        got = cross(*args)
        check(f'{args} ratio {want}', got == want)
    for i, want in enumerate(['9 : 3 : 4', '12 : 3 : 1', '9 : 7', '15 : 1', '13 : 3']):
        g.select_option('#mode', 'epi')
        g.select_option('select[data-k=pre]', index=i)
        g.fill('#p0', 'AaBb'); g.fill('#p1', 'AaBb')
        check(f'epistasis {want}', g.inner_text('.ratio') == want)
    cross('mono', 'Tt', 'Tt')
    check('genotype ratio 1:2:1', g.eval_on_selector_all('#steps .sum >> nth=0', "t => [...t[0].rows].slice(1).map(r => r.cells[3].textContent).join(':')") == '1:2:1')

    # parent lines keep subscripts and superscripts attached
    for args in [('mono','Tt','Tt'), ('mono','XBXb','XBY','1'), ('co','R/W','R/W'), ('multi','A/o','B/o')]:
        cross(*args)
        check(f'{args[0]} parent lines intact', g.evaluate("""() => [...document.querySelectorAll('#steps .pair')].slice(0,2)
          .every(p => p.childNodes.length === 3 && [...p.childNodes].every(c => c.tagName === 'SPAN'))"""))

    # screen state
    check('chi view hidden at load', g.is_hidden('#chiview'))
    g.select_option('#mode', 'mono'); g.select_option('#sex', '1'); g.select_option('#mode', 'epi')
    check('disabled inheritance shows Autosomal', g.input_value('#sex') == '0')
    g.select_option('#mode', 'link')
    check('recombinant % off by default', g.is_hidden('#rfbox') and '%' not in g.inner_text('#steps'))
    for mode, a in [('mono','AB'), ('multi','A/Z'), ('link','GNgn')]:
        g.select_option('#mode', mode); g.fill('#p0', a)
        check(f'rejects {a}', g.inner_text('#err') != '' and g.locator('.pun td').count() == 0)

    # phone width: nothing scrolls sideways
    g.set_viewport_size({'width': 360, 'height': 800})
    OVER = """() => [...document.querySelectorAll('section>div')].filter(e => e.offsetParent && e.scrollWidth > e.clientWidth + 1).length
      + (document.documentElement.scrollWidth > innerWidth ? 1 : 0)"""
    for mode in ['mono','di','co','multi','epi','link']:
        for sex in ['0','1']:
            g.select_option('#mode', mode)
            if g.is_enabled('#sex'): g.select_option('#sex', sex)
            check(f'phone width {mode} sex={sex}', g.evaluate(OVER) == 0)

    # chi-squared view
    g.click('[data-v=chiview]')
    check('only one view shows', g.is_hidden('#crosses') and g.is_visible('#chiview'))
    for i, o in enumerate(['531', '469']):
        g.fill(f'input[data-i="{i}"][data-j="1"]', o)
        g.fill(f'input[data-i="{i}"][data-j="2"]', '1')
    check('boundary shows 3.844', '3.844' in g.inner_text('#chiout'))
    check('phone width chi', g.evaluate(OVER) == 0)
    check('unequal lists rejected', g.evaluate("""() => [[['1','2','3'],['1','1']], [['1','2'],['1','1','1']]].every(([o,e]) => {
      try { chiTest(o, e, 'ratio'); return false } catch (x) { return typeof x === 'string' } })"""))
    check('critical values df 1 to 10', g.evaluate("() => CRIT.every((c, i) => Math.abs(pval(c, i + 1) - .05) < .0005)"))

    # printing from dark mode
    d = browser.new_page(color_scheme='dark')
    d.goto(URL); d.emulate_media(media='print', color_scheme='dark')
    check('dark mode prints black on white', d.evaluate("() => [getComputedStyle(document.body).backgroundColor, getComputedStyle(document.body).color]") == ['rgb(255, 255, 255)', 'rgb(0, 0, 0)'])
    check('no script errors', not errors)
    browser.close()

print(f'\n{len(fails)} failed')
sys.exit(bool(fails))
