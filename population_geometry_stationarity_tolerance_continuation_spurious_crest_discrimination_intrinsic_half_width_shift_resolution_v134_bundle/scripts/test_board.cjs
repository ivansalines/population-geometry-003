const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>')[1].split('</script>')[0]
let tick,doc={}
class Element {
 constructor(tag){this.tag=tag;this.children=[];this.attrs={}}
 setAttribute(k,v){this.attrs[k]=v}
 appendChild(x){this.children.push(x)}
 add(x){this.appendChild(x)}
 replaceChildren(){this.children=[]}
 get parentNode(){return this}
 querySelector(){return this}
 style={}
 html(){return '<'+this.tag+' '+Object.entries(this.attrs).map(([k,v])=>k+'="'+v+'"').join(' ')+'>'+(this.textContent??'')+this.children.map(e=>e.html()).join('')+'</'+this.tag+'>'}
}
let ctx=vm.createContext({document:{createElement:tag=>new Element(tag),getElementById:k=>doc[k]??=new Element('div'),createElementNS:(_,tag)=>new Element(tag)},Option:class{},setInterval(fn){tick=fn;return true},clearInterval(){tick=null}})
vm.runInContext(script,ctx)
const p=vm.runInContext("payload",ctx)
assert.strictEqual(doc.case.children.length,p.controls?10:p.preview?27:216)
if(!p.controls){
 assert.strictEqual(doc.detail.children.filter(e=>e.tag==="circle").length,16)
 for(let k=0;k<3;k++){doc["b"+k].onclick();assert.strictEqual(doc.detail.children.filter(e=>e.tag==="circle").length,11);doc["b"+k].onclick()}
 for(let pt of doc.detail.children.filter(e=>e.onclick)){pt.onclick();assert(!/NaN|undefined|Infinity/.test(doc.datum.textContent))}
 assert(!/NaN|undefined|Infinity/.test(doc.counts.textContent))
}
for(let i=0;i<doc.case.children.length;i++){
 doc.case.value=i;doc.case.onchange()
 doc.play.onclick()
 for(let j=0;j<=doc.pos.max;j++){
  if(j)tick()
  const svg=['chart','detail'].map(id=>doc[id].children.map(e=>e.html()).join("")).join('')
  assert(!/NaN|undefined|Infinity/.test(svg+doc.cards.innerHTML+doc.note.textContent+doc.status.textContent+doc.matrix.innerHTML))
  assert(doc.chart.children.filter(x=>x.tag==='circle').length==2*(doc.pos.max+1))
 }
 assert(tick===null)
 doc.chart.children.filter(x=>x.tag==='circle')[0].onclick()
 assert(doc.pos.value===0)
}
console.log('PASS',p.mode,doc.case.children.length,'cases',p.cases.reduce((s,c)=>s+c.rows.length,0),'width positions')
