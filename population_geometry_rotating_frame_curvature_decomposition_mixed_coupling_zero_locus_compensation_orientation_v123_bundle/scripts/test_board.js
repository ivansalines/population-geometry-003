const vm=require('vm'),fs=require('fs'),assert=require('assert'),el={},plots={}
const ctx={document:{getElementById:k=>el[k]||(el[k]={})},Plotly:{react(k,a){for(let t of a)assert(t.x.length===t.y.length&&t.y.every(Number.isFinite));plots[k]=a}}}
vm.createContext(ctx);vm.runInContext(fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0],ctx)
for(let r of vm.runInContext('data.frontier',ctx)){
 for(let k of ['x','model','n','sign'])el[k].value=String(r[k])
 el.sign.onchange()
 assert(plots.a[0].x.length>=33&&plots.b[0].x.length===plots.b[1].x.length&&plots.c[0].x.length>=33&&plots.d[0].x.length===17)
}
