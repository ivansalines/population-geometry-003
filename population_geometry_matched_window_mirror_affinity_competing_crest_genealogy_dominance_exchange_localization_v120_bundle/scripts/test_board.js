const vm=require('vm'),fs=require('fs'),assert=require('assert'),el={},plots={}
const ctx={document:{getElementById:k=>el[k]||(el[k]={})},Plotly:{react(k,a){for(let t of a)assert(t.x.length===t.y.length&&t.y.every(v=>v===null||Number.isFinite(v)));plots[k]=a}}}
vm.createContext(ctx);vm.runInContext(fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0],ctx)
for(let n of [256,512,1024])for(let m of ['time','arc'])for(let w of [.01,.02,.05,.1]){
 el.n.value=String(n);el.mode.value=m;el.requested.value=String(w);el.mode.onchange()
 assert(plots.a[1].x.length===1&&plots.c[0].x.length===17&&plots.b[0].x.length===33&&plots.d[0].x.length===17)
}
