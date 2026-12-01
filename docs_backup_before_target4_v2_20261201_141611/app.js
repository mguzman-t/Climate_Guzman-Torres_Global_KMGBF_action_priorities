"use strict";

const WORLD_EXTENT = [-17250000, -8400000, 17250000, 8400000];
const GROUP_LABELS = {
  priority: "Priority",
  selection: "Action selection",
  calibrated_scores: "Calibrated scores",
  target4: "Target 4",
  priority_diagnostics: "Diagnostics",
  connectivity: "Connectivity",
  target2: "Target 2"
};
const GROUP_ORDER = ["priority", "selection", "calibrated_scores", "target4", "priority_diagnostics", "connectivity", "target2"];
const PALETTE_GRADIENTS = {
  agreement: "linear-gradient(90deg,#fff,#deebf7,#9ecae1,#6baed6,#3182bd,#08519c,#08306b)",
  plasma: "linear-gradient(90deg,#fff,#f2e8f6,#0d0887,#7e03a8,#cc4778,#f89540,#f0f921)",
  viridis: "linear-gradient(90deg,#fff,#440154,#3b528b,#21918c,#5ec962,#fde725)",
  magma: "linear-gradient(90deg,#fff,#000004,#3b0f70,#8c2981,#de4968,#fcfdbf)",
  ylgn: "linear-gradient(90deg,#fff,#ffffe5,#d9f0a3,#78c679,#238443,#004529)",
  blues: "linear-gradient(90deg,#fff,#deebf7,#9ecae1,#4292c6,#08519c)",
  teal: "linear-gradient(90deg,#fff,#d8f3ee,#7fcdbb,#2c7fb8,#005824)",
  t4: "linear-gradient(90deg,#fff,#d7e9f4,#78b7d8,#0072b2,#003b5c)"
};

proj4.defs("EPSG:8857", "+proj=eqearth +lon_0=0 +datum=WGS84 +units=m +no_defs +type=crs");
ol.proj.proj4.register(proj4);
const equalEarth = ol.proj.get("EPSG:8857");
equalEarth.setExtent(WORLD_EXTENT);
equalEarth.setWorldExtent([-180, -90, 180, 90]);

const $ = id => document.getElementById(id);
const els = {
  status: $("status"), ssp: $("ssp"), radius: $("radius"), layer: $("layer"),
  opacity: $("opacity"), opacityValue: $("opacity-value"), themeTabs: $("theme-tabs"),
  legend: $("legend"), search: $("country-search"), searchButton: $("country-search-button"),
  searchResults: $("search-results"), global: $("global-view"), clear: $("clear-country"),
  kenya: $("kenya-focus"), countryPanel: $("country-panel")
};

const oceanFeature = new ol.Feature(new ol.geom.Polygon([[[-17250000,-8400000],[17250000,-8400000],[17250000,8400000],[-17250000,8400000],[-17250000,-8400000]]]));
const oceanLayer = new ol.layer.Vector({
  source: new ol.source.Vector({features:[oceanFeature]}),
  style: new ol.style.Style({fill:new ol.style.Fill({color:"#e6efec"})}), zIndex:0
});
const view = new ol.View({projection:equalEarth,center:[0,0],resolution:52000,maxResolution:155000,minResolution:160,extent:WORLD_EXTENT,constrainOnlyCenter:true,showFullExtent:true});
const map = new ol.Map({target:"map",layers:[oceanLayer],view});

let catalog = null;
let countryIndex = [];
let countrySource = null;
let countriesLayer = null;
let highlightLayer = null;
let rasterLayer = null;
let activeGroup = "priority";
let selectedCountry = null;
let currentCountryData = null;
const countryCache = new Map();

function setStatus(message, error=false){els.status.textContent=message;els.status.className=error?"status error":"status";}
function escapeHtml(value){return String(value??"").replace(/[&<>'"]/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;","'":"&#39;",'"':"&quot;"}[c]));}
function normalise(value){return String(value||"").normalize("NFD").replace(/[\u0300-\u036f]/g,"").toLowerCase().trim();}
function fmt(value,digits=1){return value===null||value===undefined||!Number.isFinite(Number(value))?"—":Number(value).toLocaleString("en-GB",{minimumFractionDigits:digits,maximumFractionDigits:digits});}
function shortAction(code){if(code===null||code===undefined)return"—";if(Number(code)===21)return"T2";if(Number(code)>=31&&Number(code)<=34)return`T3.${Number(code)-30}`;return`T${code}`;}
function unique(values){return [...new Set(values)];}
function setOptions(element,values,label){const previous=element.value;element.innerHTML="";values.forEach(value=>{const option=document.createElement("option");option.value=String(value);option.textContent=label(value);element.appendChild(option);});if(values.map(String).includes(previous))element.value=previous;}

function layersForContext(){return catalog.layers.filter(item=>item.ssp===els.ssp.value&&String(item.radius)===els.radius.value);}
function themeGroups(){return GROUP_ORDER.filter(group=>layersForContext().some(item=>item.group===group));}
function selectedLayer(){return layersForContext().filter(item=>item.group===activeGroup)[Number(els.layer.value||0)];}

function renderThemeTabs(){
  const groups=themeGroups();
  if(!groups.includes(activeGroup))activeGroup=groups[0];
  els.themeTabs.innerHTML="";
  groups.forEach(group=>{const button=document.createElement("button");button.type="button";button.className=`theme-tab${group===activeGroup?" active":""}`;button.textContent=GROUP_LABELS[group]||group;button.setAttribute("role","tab");button.setAttribute("aria-selected",String(group===activeGroup));button.addEventListener("click",()=>{activeGroup=group;renderThemeTabs();refreshLayerMenu();});els.themeTabs.appendChild(button);});
}
function refreshLayerMenu(){
  const layers=layersForContext().filter(item=>item.group===activeGroup);
  els.layer.innerHTML="";
  layers.forEach((item,index)=>{const option=document.createElement("option");option.value=String(index);option.textContent=item.title;els.layer.appendChild(option);});
  showLayer();
}
function refreshContext(){renderThemeTabs();refreshLayerMenu();if(currentCountryData)renderCountryPanel();}

function layerDescription(item){
  if(item.metric==="modal_priority")return"Action selected most frequently across available ensemble members in each cell.";
  if(item.metric==="modal_agreement")return"Share of available ensemble members supporting the modal action. This is an ensemble summary, not a probability.";
  if(item.metric==="ensemble_selection")return"Share of available ensemble members selecting this outcome, whether or not it is modal. This is not a probability.";
  if(item.metric==="mean_calibrated_score")return"Mean fixed positive-only pooled target-specific empirical percentile across available members.";
  if(item.metric==="winning_margin")return"Mean calibrated difference between the leading and second-ranked action.";
  if(item.metric==="available_member_count")return"Number of ensemble members contributing a valid result in each cell.";
  if(String(item.metric).startsWith("target4_"))return"Ensemble-mean Target 4 diagnostic on the 0–100 scale; interpreted alongside selection and calibrated scores.";
  if(item.metric==="connectivity_agreement")return"Share of available connectivity ensemble members assigning this class.";
  return"Continuous ensemble summary for the selected scenario and connectivity radius.";
}
function isPercent(item){return String(item.units||"").includes("%")||["modal_agreement","ensemble_selection","connectivity_agreement"].includes(item.metric);}
function actionGradient(item){const colour=catalog.colors[String(item.action)];return item.metric==="ensemble_selection"&&colour?`linear-gradient(90deg,#fff,${colour})`:null;}
function updateLegend(item){
  if(!item){els.legend.innerHTML="";return;}
  let html=`<h3>${escapeHtml(item.title)}</h3><p class="legend-description">${escapeHtml(layerDescription(item))}</p>`;
  if(item.kind==="categorical"){
    Object.entries(catalog.classes).forEach(([code,label])=>{html+=`<div class="legend-row"><span class="swatch" style="background:${catalog.colors[code]}"></span><span>${escapeHtml(label)}</span></div>`;});
  }else{
    const max=Number(item.max??100);const gradient=actionGradient(item)||PALETTE_GRADIENTS[String(item.palette||"plasma").toLowerCase()]||PALETTE_GRADIENTS.plasma;
    const labels=isPercent(item)?["0%","25%","50%","75%","100%"]:["0",fmt(max*.25,0),fmt(max*.5,0),fmt(max*.75,0),fmt(max,0)];
    html+=`<div class="gradient-bar" style="background:${gradient}"></div><div class="gradient-labels">${labels.map(value=>`<span>${value}</span>`).join("")}</div><p class="zero-note">Exact zero is transparent; positive values are opaque.</p>`;
  }
  els.legend.innerHTML=html;
}
function showLayer(){
  const item=selectedLayer();if(rasterLayer){map.removeLayer(rasterLayer);rasterLayer=null;}
  if(!item){setStatus("No layer is available for this selection.",true);updateLegend(null);return;}
  const source=new ol.source.ImageStatic({url:`${item.file}?v=${encodeURIComponent(catalog.schemaVersion)}`,projection:equalEarth,imageExtent:item.imageExtent.map(Number),interpolate:false});
  source.on("imageloadstart",()=>setStatus(`Loading ${item.title}…`));
  source.on("imageloadend",()=>setStatus(`${catalog.sspLabels[item.ssp]} · ${catalog.radiusLabels[String(item.radius)]} · ${item.title}`));
  source.on("imageloaderror",()=>setStatus(`Layer failed to load: ${item.file}`,true));
  rasterLayer=new ol.layer.Image({source,opacity:Number(els.opacity.value),zIndex:2});map.addLayer(rasterLayer);if(countriesLayer)countriesLayer.setZIndex(20);if(highlightLayer)highlightLayer.setZIndex(30);updateLegend(item);
}

function globalView(){map.updateSize();view.fit(WORLD_EXTENT,{size:map.getSize(),padding:[25,25,25,25],duration:350});}
function countryFeature(iso3){return countrySource?.getFeatures().find(feature=>String(feature.get("ISO_A3"))===String(iso3));}
function highlightCountry(feature,fit=true){
  if(highlightLayer){map.removeLayer(highlightLayer);highlightLayer=null;}
  if(!feature)return;
  const clone=feature.clone();highlightLayer=new ol.layer.Vector({source:new ol.source.Vector({features:[clone]}),style:new ol.style.Style({fill:new ol.style.Fill({color:"rgba(213,94,0,.12)"}),stroke:new ol.style.Stroke({color:"#d55e00",width:2.5})}),zIndex:30});map.addLayer(highlightLayer);
  if(fit)view.fit(feature.getGeometry().getExtent(),{size:map.getSize(),padding:[75,75,75,75],maxZoom:7,duration:400});
}

async function selectCountry(iso3,{fit=true}={}){
  const country=countryIndex.find(item=>item.ISO_A3===iso3);if(!country)return;
  selectedCountry=country;els.search.value=country.ADMIN||country.NAME;els.searchResults.innerHTML="";
  const feature=countryFeature(iso3);if(feature)highlightCountry(feature,fit);
  els.countryPanel.innerHTML=`<div class="loading-card">Loading ${escapeHtml(country.ADMIN||country.NAME)} national statistics…</div>`;
  try{
    let data=countryCache.get(iso3);
    if(!data){const response=await fetch(`${country.stats}?v=${encodeURIComponent(catalog.schemaVersion)}`,{cache:"no-store"});if(!response.ok)throw new Error(`HTTP ${response.status}`);data=await response.json();countryCache.set(iso3,data);}
    currentCountryData=data;renderCountryPanel();
  }catch(error){els.countryPanel.innerHTML=`<div class="loading-card">Country statistics failed to load: ${escapeHtml(error.message)}</div>`;}
}
function clearCountry(){selectedCountry=null;currentCountryData=null;els.search.value="";els.searchResults.innerHTML="";if(highlightLayer){map.removeLayer(highlightLayer);highlightLayer=null;}els.countryPanel.innerHTML=`<div class="empty-country"><span class="eyebrow">NATIONAL BRIEFING</span><h2>Select a country</h2><p>Use search or click the map to compare action portfolios, ensemble agreement and Target 4 diagnostics across all scenarios and connectivity radii.</p></div>`;}

function currentRecord(){return currentCountryData?.records.find(record=>record.ssp===els.ssp.value&&String(record.radius)===els.radius.value);}
function agreementHtml(agreement){
  const classes=agreement?.classes||[];const bar=classes.map(item=>`<span style="width:${Math.max(0,item.area_percent)}%;background:${item.colour}" title="${escapeHtml(item.label)} ${fmt(item.area_percent)}%"></span>`).join("");
  const rows=classes.map(item=>`<div class="portfolio-row"><span class="portfolio-code">${escapeHtml(item.label.replace(" agreement",""))}</span><div class="bar-track"><div class="bar-fill" style="width:${item.area_percent}%;background:${item.colour}"></div></div><span class="portfolio-value">${fmt(item.area_percent)}%</span></div>`).join("");
  return `<div class="bar-track" style="display:flex;height:13px">${bar}</div>${rows}`;
}
function portfolioHtml(record){
  return record.portfolio.filter(item=>catalog.colors[String(item.code)]&&Number(item.code)!==0&&Number(item.code)!==97).map(item=>`<div class="portfolio-row"><span class="portfolio-code">${shortAction(item.code)}</span><div class="bar-track"><div class="bar-fill" style="width:${Math.min(100,item.area_percent)}%;background:${catalog.colors[String(item.code)]}"></div></div><span class="portfolio-value">${fmt(item.area_percent)}%</span></div>`).join("");
}
function actionTableHtml(record){
  const rows=Object.values(record.action_metrics).sort((a,b)=>b.modal_area_percent-a.modal_area_percent).map(item=>`<tr><td><span class="action-dot" style="background:${catalog.colors[String(item.code)]}"></span>${shortAction(item.code)}</td><td>${fmt(item.modal_area_percent)}%</td><td>${fmt(item.mean_selection_percent)}%</td><td>${fmt(item.mean_calibrated_score)}</td></tr>`).join("");
  return `<table class="action-table"><thead><tr><th>Action</th><th>Modal area</th><th>Mean selection</th><th>Mean score</th></tr></thead><tbody>${rows}</tbody></table>`;
}
function comparisonValue(record,metric){
  if(metric==="agreement")return `${fmt(record.modal_agreement.mean_percent)}%`;
  if(metric==="t4_selection")return `${fmt(record.target4.mean_selection_percent)}%`;
  if(metric==="t4_modal")return `${fmt(record.target4.modal_area_percent)}%`;
  if(metric==="t4_score")return fmt(record.target4.mean_calibrated_score);
  return shortAction(record.leading_action_code);
}
function comparisonTable(metric){
  const radii=Object.keys(catalog.radiusLabels);const ssps=Object.keys(catalog.sspLabels);
  const head=radii.map(radius=>`<th>${escapeHtml(catalog.radiusLabels[radius])}</th>`).join("");
  const body=ssps.map(ssp=>`<tr><td>${escapeHtml(catalog.sspLabels[ssp])}</td>${radii.map(radius=>{const record=currentCountryData.records.find(item=>item.ssp===ssp&&String(item.radius)===radius);return`<td>${record?comparisonValue(record,metric):"—"}</td>`;}).join("")}</tr>`).join("");
  return `<table class="comparison-table"><thead><tr><th>Scenario</th>${head}</tr></thead><tbody>${body}</tbody></table>`;
}
function renderCountryPanel(){
  const record=currentRecord();if(!record)return;const p=currentCountryData.country;const agreement=record.modal_agreement||{};const t4=record.target4||{};
  els.countryPanel.innerHTML=`
    <span class="eyebrow">NATIONAL BRIEFING · ${escapeHtml(p.ISO_A3)}</span>
    <h2>${escapeHtml(p.ADMIN||p.NAME)}</h2>
    <div class="country-meta"><span class="meta-chip">${escapeHtml(p.CONTINENT)}</span><span class="meta-chip">${escapeHtml(p.SUBREGION)}</span><span class="meta-chip">${escapeHtml(p.REGION_WB)}</span><span class="meta-chip">${escapeHtml(p.INCOME_GRP)}</span></div>
    <div class="country-context"><span class="context-label">Selected context</span><strong>${escapeHtml(record.ssp_label)} · ${escapeHtml(record.radius_label)}</strong></div>
    <div class="metric-grid">
      <div class="metric-card"><span class="value">${fmt(record.valid_analysed_area_km2,0)} km²</span><span class="label">Fractional analysed national area</span></div>
      <div class="metric-card"><span class="value">${fmt(record.valid_analysed_cells,0)}</span><span class="label">Intersecting valid grid cells</span></div>
      <div class="metric-card"><span class="value">${fmt(agreement.mean_percent)}%</span><span class="label">Area-weighted mean modal agreement</span></div>
      <div class="metric-card"><span class="value">${fmt(record.code0_area_percent)}% / ${fmt(record.tie_area_percent)}%</span><span class="label">Code 0 / unresolved tie area</span></div>
    </div>
    <section class="brief-section"><h3>Leading national action</h3><div class="leading-action" style="border-color:${catalog.colors[String(record.leading_action_code)]||"#d55e00"}"><strong>${escapeHtml(record.leading_action_label||"No leading action")}</strong><span>${fmt(record.leading_action_modal_area_percent)}% of analysed national area is modal for this action.</span></div></section>
    <section class="brief-section"><h3>National action portfolio</h3>${portfolioHtml(record)}</section>
    <section class="brief-section"><h3>Modal-action agreement classes</h3>${agreementHtml(agreement)}</section>
    <section class="brief-section"><h3>All nine actions</h3>${actionTableHtml(record)}<p class="zero-note">Mean selection is the area-weighted national mean share of available ensemble members selecting an action; it is not a probability.</p></section>
    <section class="brief-section"><h3>Target 4 diagnostic</h3><div class="target4-grid">
      <div class="t4-card"><strong>${fmt(t4.modal_area_percent)}%</strong><span>Modal national area</span></div>
      <div class="t4-card"><strong>${fmt(t4.mean_selection_percent)}%</strong><span>Mean ensemble selection</span></div>
      <div class="t4-card"><strong>${fmt(t4.mean_calibrated_score)}</strong><span>Mean calibrated score</span></div>
      <div class="t4-card"><strong>${fmt(t4.target4_current_importance)}</strong><span>Current risk-weighted importance</span></div>
      <div class="t4-card"><strong>${fmt(t4.target4_decline_magnitude)}</strong><span>Projected decline magnitude</span></div>
      <div class="t4-card"><strong>${fmt(t4.target4_decline_breadth)}</strong><span>Taxonomic decline breadth</span></div>
      <div class="t4-card"><strong>${fmt(t4.target4_raw_score)}</strong><span>Raw competing score</span></div>
    </div></section>
    <section class="brief-section"><div class="comparison-controls"><h3>Across scenarios and radii</h3><select id="comparison-metric"><option value="leading">Leading action</option><option value="agreement">Mean agreement</option><option value="t4_selection">T4 selection</option><option value="t4_modal">T4 modal area</option><option value="t4_score">T4 calibrated score</option></select></div><div id="comparison-table">${comparisonTable("leading")}</div></section>
    <a class="download-link" href="${escapeHtml(selectedCountry.stats)}" download>Download ${escapeHtml(p.ISO_A3)} JSON</a>&nbsp;&nbsp;<a class="download-link" href="${escapeHtml(catalog.countryStatisticsCsv)}" download>Download all-country CSV</a>`;
  const comparison=$("comparison-metric");comparison.addEventListener("change",()=>{$("comparison-table").innerHTML=comparisonTable(comparison.value);});
}

function searchCountries(){
  const query=normalise(els.search.value);els.searchResults.innerHTML="";if(!query)return;
  const matches=countryIndex.map(country=>{const values=[country.ADMIN,country.NAME,country.ISO_A3].map(normalise);let score=99;if(values.some(value=>value===query))score=0;else if(values.some(value=>value.startsWith(query)))score=1;else if(values.some(value=>value.includes(query)))score=2;return{country,score};}).filter(item=>item.score<99).sort((a,b)=>a.score-b.score||String(a.country.ADMIN).localeCompare(String(b.country.ADMIN))).slice(0,7);
  if(!matches.length){els.searchResults.textContent="No country found.";return;}
  matches.forEach(({country})=>{const button=document.createElement("button");button.type="button";button.className="search-result";button.textContent=`${country.ADMIN||country.NAME} · ${country.ISO_A3}`;button.addEventListener("click",()=>selectCountry(country.ISO_A3));els.searchResults.appendChild(button);});
}

async function initialise(){
  try{
    setStatus("Loading calibrated catalogue…");
    const catalogResponse=await fetch(`catalog_png.json?v=${Date.now()}`,{cache:"no-store"});if(!catalogResponse.ok)throw new Error(`catalogue HTTP ${catalogResponse.status}`);catalog=await catalogResponse.json();if(catalog.schemaVersion!=="2.0.0")throw new Error(`unsupported catalogue schema ${catalog.schemaVersion}`);
    const countryResponse=await fetch(`${catalog.countryIndex}?v=${Date.now()}`,{cache:"no-store"});if(!countryResponse.ok)throw new Error(`country index HTTP ${countryResponse.status}`);const indexPayload=await countryResponse.json();countryIndex=indexPayload.countries||[];
    setOptions(els.ssp,Object.keys(catalog.sspLabels),value=>catalog.sspLabels[value]);setOptions(els.radius,Object.keys(catalog.radiusLabels),value=>catalog.radiusLabels[value]);els.ssp.value="ssp126";els.radius.value="6";
    countrySource=new ol.source.Vector({url:catalog.countryBoundaries,format:new ol.format.GeoJSON({dataProjection:"EPSG:8857",featureProjection:"EPSG:8857"})});
    countriesLayer=new ol.layer.Vector({source:countrySource,style:new ol.style.Style({fill:new ol.style.Fill({color:"rgba(255,255,255,0)"}),stroke:new ol.style.Stroke({color:"rgba(36,58,50,.62)",width:.75})}),zIndex:20});map.addLayer(countriesLayer);
    refreshContext();globalView();
    els.ssp.addEventListener("change",refreshContext);els.radius.addEventListener("change",refreshContext);els.layer.addEventListener("change",showLayer);
    els.opacity.addEventListener("input",()=>{if(rasterLayer)rasterLayer.setOpacity(Number(els.opacity.value));els.opacityValue.textContent=`${Math.round(Number(els.opacity.value)*100)}%`;});
    els.search.addEventListener("input",searchCountries);els.search.addEventListener("keydown",event=>{if(event.key==="Enter")searchCountries();});els.searchButton.addEventListener("click",searchCountries);els.global.addEventListener("click",globalView);els.clear.addEventListener("click",clearCountry);els.kenya.addEventListener("click",()=>selectCountry("KEN"));
    map.on("singleclick",event=>{const feature=map.forEachFeatureAtPixel(event.pixel,item=>item,{layerFilter:layer=>layer===countriesLayer,hitTolerance:4});if(feature){const iso3=String(feature.get("ISO_A3")||"");if(iso3)selectCountry(iso3,{fit:false});}});
    countrySource.on("change",()=>{if(countrySource.getState()==="ready"&&!selectedCountry){const target=indexPayload.defaultCountry||"KEN";if(countryFeature(target))selectCountry(target,{fit:true});}});
    setStatus(`Ready · ${catalog.layers.length} layers · ${countryIndex.length} countries`);
  }catch(error){console.error(error);setStatus(`Viewer initialisation failed: ${error.message}`,true);}
}

initialise();
