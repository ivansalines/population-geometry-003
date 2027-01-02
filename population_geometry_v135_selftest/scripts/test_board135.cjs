/* Offline board logic test with a mock DOM. Optional SVG export. */
const fs=require('fs'),vm=require('vm'),assert=require('assert'),path=require('path')
const html=fs.readFileSync(process.argv[2],'utf8')
const js=html.split('<script>')[1].split('</script>')[0]
const doc={}
class E {
 constructor(tag){this.tag=tag;this.children=[];this.attrs={};this.style={};this.value='';this.classList={toggle(){}}}
 setAttribute(k,v){this.attrs[k]=v}
 appendChild(x){this.children.push(x);x.parent=this}
 add(x){this.appendChild(x);if(this.children.length===1)this.value=x.value}
 remove(){this.parent.children=this.parent.children.filter(x=>x!==this)}
 replaceChildren(){this.children=[]}
 set id(k){doc[k]=this}
 html(){const attrs={...this.attrs,style:'fill:'+(this.style.fill||this.attrs.fill||(this.tag==='text'?'#3a596e':''))};
 if(!this.style.fill&&this.tag!=='text')delete attrs.style
 return '<'+this.tag+' '+Object.entries(attrs).map(([k,v])=>k+'="'+v+'"').join(' ')+'>'+(this.textContent??'')+this.children.map(c=>c.html()).join('')+'</'+this.tag+'>'}
}
for(const m of html.matchAll(/<([a-z0-9]+)[^>]*? id="([A-Za-z0-9]+)"/g))doc[m[2]]=new E(m[1])
for(const [id,value] of Object.entries({order:'32',range:'top',direction:'active'}))doc[id].value=value
let ctx=vm.createContext({document:{getElementById:k=>{if(k!=='pin')assert(doc[k],k);return doc[k]},createElementNS:(_,tag)=>new E(tag)},Option:class{constructor(t,v){this.value=String(v)}}})
vm.runInContext(js,ctx)
const D=vm.runInContext('payload',ctx)
const run=vm.runInContext('refresh',ctx)
if(process.argv[3]){
 let blocks='',y=0
 for(const [name,h] of [['shift',302],['profile',341],['probe',293]]){blocks+='<g transform="translate(0 '+y+')">'+doc[name].html()+'</g>';y+=h+10}
 fs.writeFileSync(process.argv[3],'<svg xmlns="http://www.w3.org/2000/svg" width="970" height="'+y+'" font-size="12" font-family="DejaVu Sans"><rect width="100%" height="100%" fill="white"/>'+blocks+'</svg>')
}
let total=0
for(const f of D.cases){
 for(let k of ['bridge','model','panels','tol'])doc[k].value=String(f[({bridge:'x',panels:'n'})[k]||k])
 for(const order of ['32','16'])for(const range of ['top','dip','window','all']){
  doc.order.value=order;doc.range.value=range;run()
  assert(!/NaN|undefined|Infinity/.test(['profile','probe','shift','reading','grade'].map(x=>doc[x].html()).join('')))
  const pts=doc.profile.children.filter(c=>c.onclick)
  assert(pts.length>0)
  if(range==='all')assert.equal(pts.length,D.mode==='preview'?173:345)
  pts[0].onclick();assert.equal(doc.pos.value,0);doc.next.onclick();assert.equal(doc.pos.value,1)
  doc.prev.onclick();assert.equal(doc.pos.value,0);total++
 }
}
console.log('PASS',D.mode,D.cases.length,'cases',total,'views, all sample counts, point and step controls. Mock DOM.')
