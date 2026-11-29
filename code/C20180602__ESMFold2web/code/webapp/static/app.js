const $ = (id) => document.getElementById(id);
const labels = {running:'预测中', completed:'全部完成', partial:'部分完成', failed:'预测失败', cancelled:'已取消', interrupted:'任务中断'};
const terminal = new Set(['completed','partial','failed','cancelled','interrupted']);
let jobs = [], selected = '', config = null, uploading = false;
const RESULTS_PER_PAGE = 10;
let resultPage = 1, renderedJob = null, resuming = null;
try { jobs = JSON.parse(localStorage.getItem('esmfold2-jobs') || '[]'); if (!Array.isArray(jobs)) jobs=[]; $('username').value=localStorage.getItem('esmfold2-user') || ''; } catch { jobs=[]; }
async function api(path, body) {
  const response = await fetch(path, body === undefined ? {} : {method:'POST', headers:{'Content-Type':'application/json'}, body:JSON.stringify(body)});
  const data = await response.json(); if (!response.ok) throw new Error(data.error || '请求失败'); return data;
}
function message(text, error=false) { $('form-message').textContent=text; $('form-message').className='message'+(error?' error':''); }
function remember() { try { localStorage.setItem('esmfold2-jobs',JSON.stringify(jobs.slice(0,50))); localStorage.setItem('esmfold2-user',$('username').value); } catch {} }
function history() {
  $('history').replaceChildren();
  for (const job of jobs) { const opt=document.createElement('option'); opt.value=job.id; opt.textContent=`${job.user} · ${new Date(job.created_at).toLocaleString('zh-CN',{timeZone:'Asia/Shanghai'})}`; $('history').append(opt); }
  if (!jobs.length) { const opt=document.createElement('option'); opt.textContent='暂无任务'; opt.value=''; $('history').append(opt); }
  $('history').value=selected;
}
async function resources() {
  try {
    config=await api('/api/resources'); $('gpu-count').textContent=`${config.idle} / ${config.gpus.length} 可用`;
    $('gpu-message').textContent=config.message; $('gpus').replaceChildren();
    for (const gpu of config.gpus) {
      const card=document.createElement('div'); card.className='gpu'+(gpu.warm?' warm':gpu.idle?'':' busy');
      const title=document.createElement('strong'); title.textContent=`GPU ${gpu.index}`;
      const state=document.createElement('div'); state.className='state'; state.textContent=gpu.warm?`保留 ${gpu.unload_in}s`:gpu.idle?'空闲':gpu.reserved?'预测中':'已占用';
      const memory=document.createElement('span'); memory.textContent=`${(gpu.used_mib/1024).toFixed(1)} / ${(gpu.total_mib/1024).toFixed(0)} GB`;
      const util=document.createElement('span'); util.textContent=`利用率 ${gpu.utilization}%`;
      card.append(title,state,memory,util); $('gpus').append(card);
    }
    $('limits').textContent=`单文件 ≤ ${config.max_upload/1024/1024} MB · ≤ ${config.max_records} 条序列。仅预测长度 ≤ ${config.max_length} aa 的序列；超长序列自动跳过并集中导出 FASTA。${config.num_loops} 次循环 / ${config.sampling_steps} 步采样。`;
    $('submit').disabled=uploading;
    $('unload').disabled=!config.gpus.some(g=>g.warm);
  } catch(e) { $('gpu-message').textContent=e.message; $('gpu-count').textContent='检测失败'; $('submit').disabled=uploading; }
}
function renderJob(job) {
  if (renderedJob?.id !== job.id) resultPage = 1;
  renderedJob = job;
  $('empty').hidden=true; $('job').hidden=false; $('job-status').textContent=labels[job.status] || job.status;
  $('job-progress').textContent=`${job.finished} / ${job.total} 已处理`;
  $('progress').max=job.total || 1; $('progress').value=job.total ? job.finished : (terminal.has(job.status) ? 1 : 0);
  $('filter-summary').textContent=`上传 ${job.input_total ?? job.total} 条 · 参与预测 ${job.total} 条 · 超长跳过 ${job.skipped_count || 0} 条`+(job.max_length ? `（长度上限 ${job.max_length} aa）` : '');
  $('job-message').textContent=job.message; $('job-time').textContent=new Date(job.created_at).toLocaleString('zh-CN',{timeZone:'Asia/Shanghai'})+'（北京时间）';
  $('job-gpus').textContent=(job.gpus.length ? job.gpus.map(i=>`GPU ${i}`).join(' · ') : '未使用显卡')+(job.reused_model?' · 已复用模型':''); $('job-path').textContent=job.output_dir;
  $('download').hidden=!job.download_ready; $('download').href=`/api/jobs/${job.id}/download`;
  $('download-skipped').hidden=!job.skipped_count; $('download-skipped').href=`/api/jobs/${job.id}/skipped`;
  $('cancel').hidden=terminal.has(job.status);
  $('resume').hidden=!job.can_resume;
  $('resume').disabled=resuming===job.id;
  $('resume').textContent=job.remaining ? `继续任务（${job.remaining} 条）` : '继续任务';
  renderResults(job);
}
function renderResults(job) {
  const pages = Math.max(1, Math.ceil(job.results.length / RESULTS_PER_PAGE));
  resultPage = Math.max(1, Math.min(resultPage, pages));
  $('page-info').textContent=job.results.length ? `第 ${resultPage} / ${pages} 页 · 共 ${job.results.length} 条 · 每页 10 条` : '暂无结果 · 每页 10 条';
  $('page-prev').disabled=resultPage<=1;
  $('page-next').disabled=resultPage>=pages;
  $('result-rows').replaceChildren();
  for (const r of job.results.slice((resultPage-1)*RESULTS_PER_PAGE, resultPage*RESULTS_PER_PAGE)) {
    const tr=document.createElement('tr');
    for (const text of [r.header, r.length]) { const td=document.createElement('td'); td.textContent=text; tr.append(td); }
    const status=document.createElement('td');
    if(r.status==='completed') { const a=document.createElement('a'); a.href=`/api/jobs/${job.id}/pdb/${r.file}`; a.textContent='下载 PDB'; status.append(a); }
    else { status.textContent='失败'; const detail=document.createElement('small'); detail.textContent=r.error; status.append(detail); }
    tr.append(status);
    for(const text of [r.plddt === undefined ? '—' : r.plddt.toFixed(3), r.peak_allocated_mib === undefined ? '—' : `${(r.peak_allocated_mib/1024).toFixed(2)} GB`]) { const td=document.createElement('td'); td.textContent=text; tr.append(td); }
    $('result-rows').append(tr);
  }
}
async function refreshJob() { const token=selected; if(!token)return; try { const job=await api(`/api/jobs/${token}`); if(selected===token)renderJob(job); } catch(e) { message(e.message,true); } }
function fileInfo() { const file=$('fasta').files[0]; $('file-info').textContent=file?`${file.name} · ${(file.size/1024).toFixed(1)} KB`:'尚未选择文件'; }
$('fasta').addEventListener('change',fileInfo);
for (const kind of ['dragover','dragleave','drop']) $('drop-zone').addEventListener(kind,e=>{e.preventDefault();$('drop-zone').classList.toggle('drag',kind==='dragover');if(kind==='drop' && e.dataTransfer.files.length){$('fasta').files=e.dataTransfer.files;fileInfo();}});
$('mode').addEventListener('change',()=>{$('mode-help').textContent={single:'使用 1 张卡逐条预测，无卡间通信。启动仍需至少 2 张空闲卡。',parallel:'使用最多 2 张卡分别预测不同序列，提高批量吞吐，无卡间通信。',parallel3:'使用最多 3 张卡分别预测不同序列，每张卡独立运行模型，无卡间通信。过滤后序列数少于 3 时按需减少用卡。',parallel4:'使用最多 4 张卡分别预测不同序列，每张卡独立运行模型，无卡间通信。过滤后序列数少于 4 时按需减少用卡。',cp4:'使用 4 张空闲卡协同预测同一条序列，适用于单卡显存不足；短序列通常更适合单卡。'}[$('mode').value];});
$('upload-form').addEventListener('submit',async e=>{
  e.preventDefault();const file=$('fasta').files[0];if(!file)return;
  if(file.size>(config?.max_upload || 4194304)){message('文件超过上传上限',true);return;}
  uploading=true;$('submit').disabled=true;message('正在检查资源并提交任务…');
  try { const job=await api('/api/jobs',{username:$('username').value.trim(),mode:$('mode').value,fasta:await file.text()});selected=job.id;jobs.unshift({id:job.id,user:job.user,created_at:job.created_at});remember();history();renderJob(job);message(job.total ? `任务已提交：${job.total} 条参与预测。`+(job.skipped_count ? `${job.skipped_count} 条超长序列已跳过，可下载对应 FASTA。` : '') : job.message); }
  catch(e){message(e.message,true);}finally{uploading=false;await resources();}
});
$('history').addEventListener('change',()=>{selected=$('history').value;$('log-output').hidden=true;refreshJob();});
$('page-prev').addEventListener('click',()=>{if(renderedJob && resultPage>1){resultPage--;renderResults(renderedJob);}});
$('page-next').addEventListener('click',()=>{if(renderedJob && resultPage*RESULTS_PER_PAGE<renderedJob.results.length){resultPage++;renderResults(renderedJob);}});
$('refresh').addEventListener('click',()=>{resources();refreshJob();});
$('unload').addEventListener('click',async()=>{try{$('unload').disabled=true;message((await api('/api/models/unload',{})).message);}catch(e){message(e.message,true);}finally{resources();}});
$('cancel').addEventListener('click',async()=>{try{await api(`/api/jobs/${selected}/cancel`,{});message('正在取消任务并释放显卡…');}catch(e){message(e.message,true);}});
$('resume').addEventListener('click',async()=>{
  const token=selected;if(!token || renderedJob?.id!==token || resuming)return;
  resuming=token;$('resume').disabled=true;message('正在核对已有结果并重新检查显卡资源…');
  try {
    const job=await api(`/api/jobs/${token}/resume`,{});
    if(selected===token){renderJob(job);$('log-output').hidden=true;}
    message(job.status==='running' ? '任务已继续，将保留已有 PDB 并处理剩余序列。' : job.message);
  } catch(e){message(e.message,true);} finally {resuming=null;if(renderedJob)$('resume').disabled=false;resources();refreshJob();}
});
$('logs').addEventListener('click',async()=>{try{$('log-output').textContent=(await api(`/api/jobs/${selected}/log`)).text || '模型正在启动，暂时没有日志。';$('log-output').hidden=false;}catch(e){message(e.message,true);}});
selected=jobs[0]?.id || '';history();
async function tick(){await Promise.allSettled([resources(),refreshJob()]);setTimeout(tick,3000);}tick();
