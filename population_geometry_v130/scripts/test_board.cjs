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
ctx.document.getElementById('slider').value=6
vm.runInContext(script,ctx)
for(let i=0;i<doc.case.children.length;i++){
 doc.case.value=i;doc.case.onchange()
 for(let zoom of [true,false]){
 doc.fine.checked=zoom;doc.fine.onchange()
 doc.play.onclick()
 for(let j=0;j<=12;j++){
  if(j)tick()
  const svg=['ratio','law','asym','shape','track'].map(id=>doc[id].children.map(e=>e.html()).join("")).join('')
  assert(!/NaN|undefined|Infinity/.test(svg+doc.stats.innerHTML))
 }
 assert(tick===null)
 }
 console.log(i,doc.fits.textContent)
}
