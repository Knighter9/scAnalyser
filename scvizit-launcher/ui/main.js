const el = id => document.getElementById(id);
let tiers=[];
function fill(id, values, preferred){
  const field=el(id);
  field.replaceChildren(...values.map(v=>new Option(v,v)));
  field.value=values.includes(preferred)?preferred:values[0];
}
function cpuOptions(reset=false){
  const row=tiers.find(t=>t.q===el('queue').value&&t.m===el('memory').value);
  const options=[1,2,3,4,8,12,16].filter(n=>n<=row.limit).map(String);
  const target=reset||!el('cpus').value?(row.q==='256GBv2'?'4':'8'):el('cpus').value;
  fill('cpus',options,options.includes(target)?target:options[options.length-1]);
  el('capacity').textContent=tiers.some(t=>t.q.startsWith('512'))?'SLURM assigns a node that fits your request.':'No matching 512 GB queue is currently visible.';
}
function memoryOptions(reset=false){
  const q=el('queue').value;
  const choices=tiers.filter(t=>t.q===q).map(t=>t.m);
  fill('memory',choices,reset?choices[0]:el('memory').value);
  cpuOptions(reset);
}
function loadTiers(raw){
  const next=(raw||'').split(',').map(s=>s.split(':')).filter(([q,m,n])=>/^[a-zA-Z0-9_-]+$/.test(q)&&/^\d+G$/.test(m)&&Number(n)>0).map(([q,m,n])=>({q,m,limit:Number(n)}));
  if(!next.length)throw Error('No supported resource options. Refresh the queue.');
  tiers=next;
  const prev=el('queue').value;
  fill('queue',[...new Set(tiers.map(t=>t.q))],prev);
  memoryOptions(prev!==el('queue').value);
}
el('queue').onchange=()=>memoryOptions(true);
el('memory').onchange=()=>cpuOptions();
let allocation='',last='';
let state='OFF', job='', node='', port='', busy=false, timer, confirming=false, failed=false;
let intent='', waitingToQuit=false, quitting=false, uncertain=false;
window.leaseStatus=(id,ok)=>{if(job===id)el('lease').hidden=ok};
const labels={OFF:'Disconnected',IDLE:'Ready to launch scVizIt',SUBMITTED:'Waiting for SLURM confirmation',PENDING:'Waiting for resources',STARTING:'Starting Shiny',READY:'Ready to open',OPEN:'Browser tunnel connected',STOPPING:'Ending session',COMPLETING:'Finishing session'};
function draw(progress=''){
  clearTimeout(timer);
  const off=state==='OFF', active=['READY','OPEN'].includes(state);
  el('connect').textContent=off?'Connect to HPC':'Disconnect';
  el('connect').className=off?'':'secondary';
  el('user').disabled=!off||busy;
  el('connect').disabled=busy||confirming;
  el('refresh').disabled=off||busy||confirming;
  el('hint').textContent=off?'Use the UTSW network or VPN. SSH will prompt you to sign in.':'Connected through nucleus.biohpc.swmed.edu';
  el('status').textContent=progress||labels[state]||state;
  el('status').dataset.color=busy?'busy':active?'good':job?'busy':'';
  el('section').textContent=state==='IDLE'?'Start scVizIt':'scVizIt session';
  el('resources').hidden=state!=='IDLE';
  for(const k of ['queue','memory','cpus'])el(k).disabled=busy;
  el('allocation').hidden=!allocation||!job;
  el('allocation').textContent=allocation;
  el('info').textContent=off?'Connect to check for an existing session.':!job?last||'No active scVizIt job. Choose your resources below.':['Job '+job,node,port?'127.0.0.1:'+port:''].filter(Boolean).join('  ·  ');
  el('primary').disabled=busy||confirming||(!active&&(failed||state!=='IDLE'));
  el('primary').textContent=active?'Open scVizIt in browser':job?'Waiting for session…':'Launch scVizIt';
  el('relay').hidden=!(failed&&active&&!busy&&!confirming);
  el('end').hidden=confirming||!job||['COMPLETING','STOPPING'].includes(state);
  el('end').disabled=busy;
  el('confirm').hidden=!confirming;
  if(confirming){
    const dialog=el('confirm');
    el('question').textContent='Job '+job+' will stop. Download any results you want to keep before continuing.'+
      (intent==='disconnect'?' Disconnecting only gives new sessions up to 15 minutes to reconnect. Unsaved browser work may be lost.':'');
    el('stop').textContent=({quit:'End session and quit',disconnect:'End and disconnect',end:'End session'})[intent];
    el('detach').hidden=intent!=='disconnect';
    if(!dialog.open)dialog.showModal();
    el('cancel').focus();
  }
  if(!busy&&!confirming&&!failed&&(job||state==='IDLE'))timer=setTimeout(()=>act('status'),active||!job?30000:6000);
}
async function act(action){
  if(busy||confirming)return false;
  let succeeded=false;
  const user=el('user').value.trim();
  if(!/^[a-zA-Z][a-zA-Z0-9_]{1,31}$/.test(user)){el('error').textContent='Enter your BioHPC username.';el('error').hidden=false;return}
  busy=true;confirming=false;failed=false;el('error').hidden=true;
  draw(({connect:'Connecting to BioHPC…',open:'Connecting through BioHPC…',direct:'Signing in to the compute node…',start:'Submitting job…',end:'Ending session…',disconnect:'Disconnecting…'})[action]);
  try{
    const resources=['queue','memory','cpus'].map(k=>el(k).value).join(':');
    const result=await window.__TAURI__.core.invoke('session',{action,user,job,resources});
    if(action==='end'&&result!=='STOPPING '+job)throw Error('Cancellation was not confirmed. Refresh before trying again.');
    const previous=job;
    let queue,mem,cpu;
    [state,job='',node='',port='',queue,mem,cpu]=result.split(' ');
    last=''; allocation='';
    if(state==='IDLE'){
      const caps=port;
      if(job && job!=='-')last='No active scVizIt job. Last job '+job+' · '+(node==='UNKNOWN'?'outcome unavailable':node.replaceAll('_',' ').toLowerCase())+'.';
      job=node=port='';loadTiers(caps);
    }
    if(node==='-')node='';
    if(port==='-')port='';
    if(queue&&mem&&cpu)allocation=queue+' · '+mem+' memory · '+cpu+' CPU'+(cpu==='1'?'':'s');
    if(state==='OFF')last='';
    if(previous!==job||state==='STOPPING')el('lease').hidden=true;
    uncertain=false;succeeded=true;
  }catch(e){
    if(action==='start')uncertain=true;
    failed=true;el('error').textContent=String(e);el('error').hidden=false;
    if(action==='connect')await window.__TAURI__.core.invoke('session',{action:'disconnect',user,job:'',resources:''}).catch(()=>{});
  }finally{window.clearAuth?.();busy=false;draw()}
  if(waitingToQuit){
    waitingToQuit=false;
    if(action!=='end'||succeeded)await window.requestQuit();
  }
  return succeeded;
}
function ask(mode){
  if(confirming||busy||quitting)return;
  intent=mode;confirming=true;draw();
}
function dismiss(){
  confirming=false;el('confirm').close();draw();
}
async function leave(quit){
  if(quitting)return;
  quitting=true;
  try{
    if(state!=='OFF' && !(await act('disconnect')))return;
    if(quit)await window.__TAURI__.core.invoke('finish_quit');
  }finally{quitting=false}
}
window.requestQuit=async()=>{
  if(quitting||confirming)return;
  if(busy){waitingToQuit=true;return}
  if(uncertain && !(await act('status')))return;
  if(job&&!['STOPPING','COMPLETING'].includes(state))return ask('quit');
  return leave(true);
};
document.querySelector('form').onsubmit=e=>{
  e.preventDefault();
  if(state==='OFF')return act('connect');
  if(job&&!['STOPPING','COMPLETING'].includes(state))return ask('disconnect');
  return leave(false);
};
el('refresh').onclick=()=>act('status');
el('primary').onclick=()=>act(state==='IDLE'?'start':state==='OPEN'?'open':'direct');
el('relay').onclick=()=>act('open');
el('end').onclick=()=>ask('end');
el('cancel').onclick=dismiss;
el('confirm').oncancel=e=>{e.preventDefault();dismiss()};
el('detach').onclick=()=>{dismiss();return leave(false)};
el('stop').onclick=async()=>{
  if(!confirming)return;
  const next=intent;
  dismiss();
  if(await act('end') && next!=='end')await leave(next==='quit');
};
draw();
