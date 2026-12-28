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
ctx.document.getElementById('drift').value=-2
vm.runInContext(script,ctx)
for(let i=0;i<doc.case.children.length;i++){
 doc.case.value=i;doc.case.onchange();
 for(let id of ['plus','edge','minus','near']){
  doc[id].onclick();
  const svg=['margin','local','rate'].map(id=>doc[id].children[0].children.map(e=>e.html()).join('')).join('');
  assert(!/NaN|undefined|Infinity/.test(svg+doc.arm.attrs.transform))
  if(id==='edge')assert(vm.runInContext('bands.length===1 && bands[0][1]===P.length-1',ctx))
 }
 assert(vm.runInContext('bands.length===1 && first<bands[0][0]',ctx))
 doc.play.onclick();let turns=[],last=doc.state.textContent.split('/')[0]
 while(tick){tick();let s=doc.state.textContent.split('/')[0];if(s!==last){turns.push(s);last=s}}
 assert(turns.length===2);console.log(i,doc.return.textContent)
}
