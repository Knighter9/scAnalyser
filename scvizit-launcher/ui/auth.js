(()=>{
 const by=id=>document.getElementById(id), dialog=by('auth'), fields=by('fields');
 let pending=null;
 window.clearAuth=()=>{fields.replaceChildren();pending=null;if(dialog.open)dialog.close()};
 async function respond(allow){
   if(!pending)return;
   const id=pending.id;
   const values=allow?Array.from(fields.querySelectorAll('input'),x=>x.value):null;
   window.clearAuth();
   try {await window.__TAURI__.core.invoke('native_ssh_reply',{id,values})}
   catch{by('error').textContent='Authentication request expired.';by('error').hidden=false}
   finally{if(values)values.fill('')}
 }
 by('authform').onsubmit=e=>{e.preventDefault();respond(true)};
 dialog.oncancel=e=>{e.preventDefault();respond(false)};
 by('dismiss').onclick=()=>respond(false);
 window.__TAURI__.event.listen('scviz-ssh-challenge',({payload})=>{
   window.clearAuth();pending=payload;
   by('title').textContent=payload.title;
   by('message').textContent=payload.message;
   by('accept').textContent=payload.kind==='hostkey'?'Trust verified key':'Continue';
   for(const field of payload.prompts){
     const label=document.createElement('label'),input=document.createElement('input');
     label.textContent=field.label;input.type=field.echo?'text':'password';input.autocomplete='off';
     label.append(input);fields.append(label)
   }
   dialog.showModal();(fields.querySelector('input')||by('dismiss')).focus();
 });
})();
