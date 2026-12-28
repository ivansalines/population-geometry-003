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
let ctx=vm.createContext({document:{getElementById:k=>doc[k]??=new Element('div'),createElementNS:(_,tag)=>new Element(tag)},Option:class{},setInterval(fn){tick=fn;return true},clearInterval(){tick=null}})
vm.runInContext(script,ctx)
for(let i=0;i<doc.case.children.length;i++){
 doc.case.value=i;doc.case.onchange();doc.reset.onclick();assert(doc.state.textContent.includes("Closing"))
 doc.play.onclick();tick();tick();assert(+doc.slider.value===2)
 doc.jump.onclick();assert(doc.state.textContent.includes("Minimum"));assert(tick===null)
 let graphs=['width','gap','phase','slopes','peak','trough']
 let svg=graphs.map((id,index)=>'<g transform="translate('+520*(index%2)+' '+210*Math.floor(index/2)+')">'+doc[id].children[0].children.map(e=>e.html()).join('')+'</g>').join('')
 assert(!/NaN|undefined|Infinity/.test(svg))
 doc.play.onclick();while(tick)tick();assert(doc.state.textContent.includes('Opening'));console.log(i,doc.state.textContent)
}
