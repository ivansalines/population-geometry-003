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
for(const [id,value] of [['ratio',1],['clock',0],['drift',0]])ctx.document.getElementById(id).value=value
vm.runInContext(script,ctx)
for(let i=0;i<doc.case.children.length;i++){
 doc.case.value=i;doc.case.onchange();doc.reset.onclick()
 doc.play.onclick();tick();tick();assert(+doc.slider.value===2)
 for(const b of doc.jumps.children){b.onclick();assert(doc.detail.textContent.includes('refined f'));assert(tick===null)}
 for(let [r,k,l] of [[.25,-.5,0],[4,.5,0],[1,0,2],[1,0,-2]]){
  doc.ratio.value=r;doc.clock.value=k;doc.drift.value=l;doc.drift.onchange()
  let svg=['omega','angles','orient','curves','mean'].map(id=>doc[id].children[0].children.map(e=>e.html()).join("")).join('')
  assert(!/NaN|undefined|Infinity/.test(svg+doc.arm.attrs.transform))
  if(l===0)assert(vm.runInContext('P.every(q=>(q.rate>0)===(q.obs>0))',ctx))
 }
 doc.clear.onclick();assert(doc.a0.textContent===doc.a1.textContent)
 doc.play.onclick();while(tick)tick();console.log(i,doc.state.textContent)
}
