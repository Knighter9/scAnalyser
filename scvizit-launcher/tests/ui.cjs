const vm=require('node:vm'),fs=require('node:fs'),assert=require('node:assert/strict');
const ui={},get=k=>ui[k]??={dataset:{},replaceChildren(...list){this.items=list}};
const actions=[];
const ctx={localStorage:{getItem:()=>"/test/bin/scvizit_v3.sh",setItem(){}},Option:class{constructor(v){this.value=v}},document:{getElementById:get,querySelector:get},window:{__TAURI__:{core:{invoke:async(_,a)=>{actions.push(a.action);if(a.action==='direct')throw Error('Compute sign-in canceled');return ({connect:'READY 10001 NodeA01',open:'OPEN 10001 NodeA01 22501',end:'STOPPING 10001',disconnect:'OFF'})[a.action]}}}},setTimeout(){},clearTimeout(){}};
vm.runInNewContext(fs.readFileSync('ui/main.js','utf8'),ctx);
(async()=>{
assert(ui.primary.disabled);
get('user').value='example01';
await ctx.act('connect');assert.equal(ui.primary.textContent,'Open scVizIt in browser');
await ui.primary.onclick();assert.equal(actions.at(-1),'direct');
assert.equal(ui.primary.disabled,false);assert.equal(ui.relay.hidden,false);
await ui.relay.onclick();assert.equal(actions.at(-1),'open');assert.match(ui.info.textContent,/22501/);
assert.equal(ui.relay.hidden,true);
await ui.primary.onclick();assert.equal(actions.at(-1),'open');
ui.end.onclick(); assert(!ui.confirm.hidden);ui.cancel.onclick();assert(ui.confirm.hidden);
ui.end.onclick();await ui.stop.onclick();assert.equal(ui.status.textContent,'Ending session');
await ctx.act('disconnect');assert.equal(ui.status.textContent,'Disconnected');
let sent;
ctx.window.__TAURI__.core.invoke=async(_,a)=>{sent=a;return a.action==='connect'?'IDLE 123 TIMEOUT 256GBv2:64G:16,256GBv2:192G:16,512GBv2:256G:16,512GBv2:448G:8':'SUBMITTED 124'};
await ctx.act('connect');
assert.equal(ui.resources.hidden,false);
assert.match(ui.info.textContent,/timeout/);
assert.equal(ui.cpus.value,'4');
ui.queue.value='512GBv2';ui.queue.onchange();
assert.equal(ui.memory.value,'256G');assert.equal(ui.cpus.value,'8');
ui.cpus.value='16';ui.memory.value='448G';ui.memory.onchange();
assert.equal(ui.cpus.value,'8');
ui.queue.value='256GBv2';ui.queue.onchange();
ui.memory.value='192G'; ui.queue.value='256GBv2'; ui.cpus.value='2';
await ui.primary.onclick();
assert.equal(sent.resources,'256GBv2:192G:2');
assert.equal(ui.resources.hidden,true);
console.log('PASS - UI transitions')
})()
