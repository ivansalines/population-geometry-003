const vm=require('vm'),fs=require('fs'),assert=require('assert'),el={},plots={}
const ctx={document:{getElementById:k=>el[k]||(el[k]={})},Plotly:{react(k,a){for(let t of a)assert(t.x.length===t.y.length&&t.y.every(Number.isFinite));plots[k]=a}}}
vm.createContext(ctx);vm.runInContext(fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0],ctx)
for(let r of vm.runInContext('data.crests',ctx).filter(q=>q.n===vm.runInContext('data.crests[0].n',ctx))){
 for(let k of ['x','model','frame'])el[k].value=String(r[k])
 el.frame.onchange()
 assert(plots.a[0].x.length===17&&plots.b[0].x.length===17&&plots.c[0].x.length===101&&plots.d[0].x.length===3)
}
