/* Results page: group filtering, search and target highlight. */
(function(){
  const cards=[...document.querySelectorAll('#visual-index .results-index-card')];
  const groups=[...document.querySelectorAll('#visual-index .results-group')];
  const chips=[...document.querySelectorAll('#results-group-filters .filter-chip')];
  const search=document.getElementById('results-search');
  const count=document.getElementById('results-count');
  let active='all';
  function apply(){
    const q=(search.value||'').trim().toLowerCase();
    let visible=0;
    for(const g of groups){
      const gkey=g.dataset.group; let gvis=0;
      for(const c of g.querySelectorAll('.results-index-card')){
        const match=(active==='all'||active===gkey)&&(!q||c.dataset.search.includes(q));
        c.hidden=!match; if(match){gvis++;visible++;}
      }
      g.hidden=gvis===0;
    }
    count.textContent=visible+' result'+(visible===1?'':'s')+' shown'+(active==='all'?'':(' in '+active+' group'))+(q?' matching “'+search.value.trim()+'”':'');
  }
  chips.forEach(b=>b.addEventListener('click',()=>{
    active=b.dataset.group;
    chips.forEach(x=>x.classList.toggle('active',x===b));
    apply();
  }));
  search.addEventListener('input',apply);
  apply();
  // Highlight target section after anchor navigation.
  window.addEventListener('hashchange',()=>{
    document.querySelectorAll('.result-section.target').forEach(e=>e.classList.remove('target'));
    const el=location.hash?document.getElementById(location.hash.slice(1)):null;
    if(el) el.classList.add('target');
  });
})();

