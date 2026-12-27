const vm=require('vm'),fs=require('fs'),assert=require('assert'),el={},plots={}
const ctx={document:{getElementById:k=>el[k]||(el[k]={})},Plotly:{react(k,a){for(let t of a)assert(t.x.length===t.y.length&&t.y.every(v=>v===null||Number.isFinite(v)));plots[k]=a}}}
vm.createContext(ctx);vm.runInContext(fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0],ctx)
for(let m of ['linear2','linear4','hermite'])for(let w of [0,1/256,1/128]){
 el.radius.value=String(w);el.method.value=m;el.method.onchange()
 assert(plots.a.length===3&&plots.a[0].x.length===10&&plots.b[0].x.length===17&&plots.c[0].x.length===17&&plots.d[0].x.length===17)
}
