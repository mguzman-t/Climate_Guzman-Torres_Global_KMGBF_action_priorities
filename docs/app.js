"use strict";

const WORLD_EXTENT = [-17250000, -8400000, 17250000, 8400000];

const GROUP_LABELS = {
  priority: "Leading action",
  selection: "Action patterns",
  target4: "Target 4"
};

const GROUP_ORDER = ["priority", "selection", "target4"];

const HIDDEN_METRICS = new Set([
  "available_member_count",
  "winning_margin",
  "target4_raw_score",
  "no_positive_action",
  "unresolved_tie"
]);

const PALETTE_GRADIENTS = {
  agreement: "linear-gradient(90deg,#fff,#deebf7,#9ecae1,#6baed6,#3182bd,#08519c,#08306b)",
  plasma: "linear-gradient(90deg,#fff,#f2e8f6,#0d0887,#7e03a8,#cc4778,#f89540,#f0f921)",
  viridis: "linear-gradient(90deg,#fff,#440154,#3b528b,#21918c,#5ec962,#fde725)",
  magma: "linear-gradient(90deg,#fff,#000004,#3b0f70,#8c2981,#de4968,#fcfdbf)",
  blues: "linear-gradient(90deg,#fff,#deebf7,#9ecae1,#4292c6,#08519c)",
  teal: "linear-gradient(90deg,#fff,#d8f3ee,#7fcdbb,#2c7fb8,#005824)",
  t4: "linear-gradient(90deg,#fff,#d7e9f4,#78b7d8,#0072b2,#003b5c)"
};

const AGREEMENT_THRESHOLDS = {
  low: "<40%",
  moderate: "40–<60%",
  high: "60–<80%",
  very_high: "≥80%"
};

proj4.defs(
  "EPSG:8857",
  "+proj=eqearth +lon_0=0 +datum=WGS84 +units=m +no_defs +type=crs"
);
ol.proj.proj4.register(proj4);

const equalEarth = ol.proj.get("EPSG:8857");
equalEarth.setExtent(WORLD_EXTENT);
equalEarth.setWorldExtent([-180, -90, 180, 90]);

const $ = id => document.getElementById(id);

const els = {
  status: $("status"),
  ssp: $("ssp"),
  radius: $("radius"),
  layer: $("layer"),
  opacity: $("opacity"),
  opacityValue: $("opacity-value"),
  themeTabs: $("theme-tabs"),
  legend: $("legend"),
  search: $("country-search"),
  searchButton: $("country-search-button"),
  searchResults: $("search-results"),
  global: $("global-view"),
  clear: $("clear-country"),
  kenya: $("kenya-focus"),
  countryPanel: $("country-panel")
};

const oceanFeature = new ol.Feature(
  new ol.geom.Polygon([[
    [-17250000, -8400000],
    [17250000, -8400000],
    [17250000, 8400000],
    [-17250000, 8400000],
    [-17250000, -8400000]
  ]])
);

const oceanLayer = new ol.layer.Vector({
  source: new ol.source.Vector({ features: [oceanFeature] }),
  style: new ol.style.Style({
    fill: new ol.style.Fill({ color: "#e6efec" })
  }),
  zIndex: 0
});

const view = new ol.View({
  projection: equalEarth,
  center: [0, 0],
  resolution: 52000,
  maxResolution: 155000,
  minResolution: 160,
  extent: WORLD_EXTENT,
  constrainOnlyCenter: true,
  showFullExtent: true
});

const map = new ol.Map({
  target: "map",
  layers: [oceanLayer],
  view
});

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

function setStatus(message, error = false) {
  els.status.textContent = message;
  els.status.className = error ? "status error" : "status";
}

function escapeHtml(value) {
  return String(value ?? "").replace(/[&<>'"]/g, character => ({
    "&": "&amp;",
    "<": "&lt;",
    ">": "&gt;",
    "'": "&#39;",
    '"': "&quot;"
  })[character]);
}

function normalise(value) {
  return String(value || "")
    .normalize("NFD")
    .replace(/[\u0300-\u036f]/g, "")
    .toLowerCase()
    .trim();
}

function fmt(value, digits = 1) {
  if (value === null || value === undefined || !Number.isFinite(Number(value))) {
    return "—";
  }
  const threshold = 0.5 * (10 ** -digits);
  const number = Math.abs(Number(value)) < threshold ? 0 : Number(value);
  return number.toLocaleString("en-GB", {
    minimumFractionDigits: digits,
    maximumFractionDigits: digits
  });
}

function clamp100(value) {
  return Math.max(0, Math.min(100, Number(value)));
}

function shortAction(code) {
  if (code === null || code === undefined) return "—";
  const number = Number(code);
  if (number === 21) return "T2";
  if (number >= 31 && number <= 34) return `T3.${number - 30}`;
  return `T${number}`;
}

function setOptions(element, values, label) {
  const previous = element.value;
  element.innerHTML = "";
  values.forEach(value => {
    const option = document.createElement("option");
    option.value = String(value);
    option.textContent = label(value);
    element.appendChild(option);
  });
  if (values.map(String).includes(previous)) element.value = previous;
}

function publicLayerGroup(layer) {
  const group = String(layer.group || "").toLowerCase();

  if (["coprioritisation", "co-prioritisation", "action_t4", "action-t4"].includes(group)) {
    return "target4";
  }

  if (["calibrated_scores", "action_scores"].includes(group)) {
    return "selection";
  }

  if (["priority_diagnostics", "diagnostics"].includes(group)) {
    return null;
  }

  return group;
}

function isPublicLayer(layer) {
  const metric = String(layer.metric || "").toLowerCase();
  if (publicLayerGroup(layer) === null) return false;
  if (HIDDEN_METRICS.has(metric)) return false;
  return true;
}

function publicLayersForContext() {
  return catalog.layers
    .filter(isPublicLayer)
    .filter(item => item.ssp === els.ssp.value && String(item.radius) === els.radius.value)
    .map(item => ({ ...item, publicGroup: publicLayerGroup(item) }));
}

function themeGroups() {
  return GROUP_ORDER.filter(group =>
    publicLayersForContext().some(item => item.publicGroup === group)
  );
}

function selectedLayer() {
  return publicLayersForContext()
    .filter(item => item.publicGroup === activeGroup)[Number(els.layer.value || 0)];
}

function renderThemeTabs() {
  const groups = themeGroups();
  if (!groups.includes(activeGroup)) activeGroup = groups[0];
  els.themeTabs.innerHTML = "";

  groups.forEach(group => {
    const button = document.createElement("button");
    button.type = "button";
    button.className = `theme-tab${group === activeGroup ? " active" : ""}`;
    button.textContent = GROUP_LABELS[group] || group;
    button.setAttribute("role", "tab");
    button.setAttribute("aria-selected", String(group === activeGroup));
    button.addEventListener("click", () => {
      activeGroup = group;
      renderThemeTabs();
      refreshLayerMenu();
    });
    els.themeTabs.appendChild(button);
  });
}

function refreshLayerMenu() {
  const layers = publicLayersForContext().filter(item => item.publicGroup === activeGroup);
  els.layer.innerHTML = "";
  layers.forEach((item, index) => {
    const option = document.createElement("option");
    option.value = String(index);
    option.textContent = item.title;
    els.layer.appendChild(option);
  });
  showLayer();
}

function refreshContext() {
  renderThemeTabs();
  refreshLayerMenu();
  if (currentCountryData) renderCountryPanel();
}

function layerDescription(item) {
  if (item.metric === "modal_priority") {
    return "Conservation action selected most frequently across available ensemble members.";
  }
  if (item.metric === "modal_agreement") {
    return "Percentage of available ensemble members supporting the leading action in each cell.";
  }
  if (item.metric === "ensemble_selection") {
    return "Percentage of available ensemble members selecting this conservation action.";
  }
  if (item.metric === "mean_calibrated_score") {
    return "Mean calibrated priority score for this conservation action on a 0–100 scale.";
  }
  if (item.metric === "target4_crosscutting_score") {
    return "Priority for currently declining threatened and Near Threatened vertebrates, combining present importance with projected decline.";
  }
  if (item.metric === "coprioritisation_mean_t4_within_action") {
    return "Mean Target 4 priority where this conservation action is selected.";
  }
  if (item.metric === "coprioritisation_t4_signal_allocation") {
    return "Share of national area-weighted Target 4 priority occurring where this conservation response is selected.";
  }
  if (item.metric === "target4_current_importance") {
    return "Relative conservation importance for currently declining CR, EN, VU and NT vertebrates.";
  }
  if (item.metric === "target4_decline_magnitude") {
    return "Mean projected proportional decline in risk-weighted richness.";
  }
  if (item.metric === "target4_decline_breadth") {
    return "Percentage of assessed vertebrate groups projected to decline, averaged across ensemble members.";
  }
  return "Ensemble summary for the selected scenario and connectivity radius.";
}

function isPercent(item) {
  return String(item.units || "").includes("%") || [
    "modal_agreement",
    "ensemble_selection",
    "coprioritisation_t4_signal_allocation"
  ].includes(item.metric);
}

function layerGradient(item) {
  const actionColour = catalog.colors[String(item.action)];
  if (
    (item.metric === "ensemble_selection" || item.palette === "action_t4_signal") &&
    actionColour
  ) {
    return `linear-gradient(90deg,#fff,${actionColour})`;
  }
  return PALETTE_GRADIENTS[String(item.palette || "plasma").toLowerCase()]
    || PALETTE_GRADIENTS.plasma;
}

function updateLegend(item) {
  if (!item) {
    els.legend.innerHTML = "";
    return;
  }

  let html = `<h3>${escapeHtml(item.title)}</h3>`;
  html += `<p class="legend-description">${escapeHtml(layerDescription(item))}</p>`;

  if (item.kind === "categorical") {
    Object.entries(catalog.classes).forEach(([code, label]) => {
      html += `<div class="legend-row"><span class="swatch" style="background:${catalog.colors[code]}"></span><span>${escapeHtml(label)}</span></div>`;
    });
  } else {
    const maximum = Number(item.max ?? 100);
    const labels = isPercent(item)
      ? ["0%", "25%", "50%", "75%", "100%"]
      : ["0", fmt(maximum * 0.25, 0), fmt(maximum * 0.5, 0), fmt(maximum * 0.75, 0), fmt(maximum, 0)];

    html += `<div class="gradient-bar" style="background:${layerGradient(item)}"></div>`;
    html += `<div class="gradient-labels">${labels.map(value => `<span>${value}</span>`).join("")}</div>`;
  }

  els.legend.innerHTML = html;
}

function showLayer() {
  const item = selectedLayer();
  if (rasterLayer) {
    map.removeLayer(rasterLayer);
    rasterLayer = null;
  }

  if (!item) {
    setStatus("No layer is available for this selection.", true);
    updateLegend(null);
    return;
  }

  const source = new ol.source.ImageStatic({
    url: `${item.file}?v=${encodeURIComponent(catalog.schemaVersion)}`,
    projection: equalEarth,
    imageExtent: item.imageExtent.map(Number),
    interpolate: false
  });

  source.on("imageloadstart", () => setStatus(`Loading ${item.title}…`));
  source.on("imageloadend", () => setStatus(
    `${catalog.sspLabels[item.ssp]} · ${catalog.radiusLabels[String(item.radius)]} · ${item.title}`
  ));
  source.on("imageloaderror", () => setStatus(`Layer failed to load: ${item.file}`, true));

  rasterLayer = new ol.layer.Image({
    source,
    opacity: Number(els.opacity.value),
    zIndex: 2
  });
  map.addLayer(rasterLayer);
  if (countriesLayer) countriesLayer.setZIndex(20);
  if (highlightLayer) highlightLayer.setZIndex(30);
  updateLegend(item);
}

function globalView() {
  map.updateSize();
  view.fit(WORLD_EXTENT, {
    size: map.getSize(),
    padding: [25, 25, 25, 25],
    duration: 350
  });
}

function countryFeature(iso3) {
  return countrySource?.getFeatures().find(
    feature => String(feature.get("WEB_ID")) === String(iso3)
  );
}

function highlightCountry(feature, fit = true) {
  if (highlightLayer) {
    map.removeLayer(highlightLayer);
    highlightLayer = null;
  }
  if (!feature) return;

  highlightLayer = new ol.layer.Vector({
    source: new ol.source.Vector({ features: [feature.clone()] }),
    style: [
      new ol.style.Style({
        fill: new ol.style.Fill({ color: "rgba(255,255,255,0)" }),
        stroke: new ol.style.Stroke({ color: "rgba(255,255,255,.96)", width: 6 })
      }),
      new ol.style.Style({
        fill: new ol.style.Fill({ color: "rgba(255,255,255,0)" }),
        stroke: new ol.style.Stroke({ color: "#111827", width: 2.6 })
      })
    ],
    zIndex: 30
  });
  map.addLayer(highlightLayer);

  if (fit) {
    view.fit(feature.getGeometry().getExtent(), {
      size: map.getSize(),
      padding: [75, 75, 75, 75],
      maxZoom: 7,
      duration: 400
    });
  }
}

async function selectCountry(iso3, { fit = true } = {}) {
  const country = countryIndex.find(item => item.WEB_ID === iso3);
  if (!country) return;

  selectedCountry = country;
  els.search.value = country.ADMIN || country.NAME;
  els.searchResults.innerHTML = "";

  const feature = countryFeature(iso3);
  if (feature) highlightCountry(feature, fit);

  els.countryPanel.innerHTML = `<div class="loading-card">Loading ${escapeHtml(country.ADMIN || country.NAME)} national statistics…</div>`;

  try {
    let data = countryCache.get(iso3);
    if (!data) {
      const response = await fetch(
        `${country.stats}?v=${encodeURIComponent(catalog.schemaVersion)}`,
        { cache: "no-store" }
      );
      if (!response.ok) throw new Error(`HTTP ${response.status}`);
      data = await response.json();
      countryCache.set(iso3, data);
    }
    currentCountryData = data;
    renderCountryPanel();
  } catch (error) {
    els.countryPanel.innerHTML = `<div class="loading-card">Country statistics failed to load: ${escapeHtml(error.message)}</div>`;
  }
}

function clearCountry() {
  selectedCountry = null;
  currentCountryData = null;
  els.search.value = "";
  els.searchResults.innerHTML = "";

  if (highlightLayer) {
    map.removeLayer(highlightLayer);
    highlightLayer = null;
  }

  els.countryPanel.innerHTML = `
    <div class="empty-country">
      <span class="eyebrow">NATIONAL BRIEFING</span>
      <h2>Select a country</h2>
      <p>Use search or click the map to compare the eight-action portfolio, ensemble agreement and Target 4 conservation priority.</p>
    </div>`;
}

function currentRecord() {
  return currentCountryData?.records.find(
    record => record.ssp === els.ssp.value && String(record.radius) === els.radius.value
  );
}

function portfolioHtml(record) {
  const items = record.modal_portfolio || record.portfolio || [];
  return items
    .filter(item => catalog.conservationActionCodes.includes(Number(item.code)))
    .map(item => `
      <div class="portfolio-row">
        <span class="portfolio-code">${shortAction(item.code)}</span>
        <div class="bar-track"><div class="bar-fill" style="width:${Math.min(100, item.area_percent)}%;background:${catalog.colors[String(item.code)]}"></div></div>
        <span class="portfolio-value">${fmt(item.area_percent)}%</span>
      </div>`)
    .join("");
}

function agreementHtml(agreement) {
  const classes = agreement?.classes || [];
  const segmented = classes.map(item => `
    <span style="width:${Math.max(0, item.area_percent)}%;background:${item.colour}"
      title="${escapeHtml(item.label)} ${AGREEMENT_THRESHOLDS[item.key] || ""}: ${fmt(item.area_percent)}% of analysed national area"></span>`).join("");

  const rows = classes.map(item => `
    <div class="agreement-row">
      <span class="agreement-name">${escapeHtml(item.label.replace(" agreement", ""))}</span>
      <span class="threshold-chip">${escapeHtml(AGREEMENT_THRESHOLDS[item.key] || "")}</span>
      <div class="bar-track"><div class="bar-fill" style="width:${item.area_percent}%;background:${item.colour}"></div></div>
      <span class="portfolio-value">${fmt(item.area_percent)}%</span>
    </div>`).join("");

  return `
    <p class="section-explainer">Percentage of analysed national area in each modal-agreement class.</p>
    <div class="agreement-stack" aria-label="Agreement-class area shares">${segmented}</div>
    ${rows}`;
}

function actionAllocationTableHtml(record) {
  const metrics = Object.values(record.action_metrics || {}).sort(
    (a, b) => Number(b.ensemble_weighted_allocation_percent ?? -1)
      - Number(a.ensemble_weighted_allocation_percent ?? -1)
  );

  const rows = metrics.map(item => `
    <tr>
      <td><span class="action-dot" style="background:${catalog.colors[String(item.code)]}"></span>${shortAction(item.code)}</td>
      <td>${fmt(item.ensemble_weighted_allocation_percent)}%</td>
      <td>${fmt(item.mean_calibrated_score)}</td>
    </tr>`).join("");

  return `
    <div class="table-scroll">
      <table class="action-table">
        <thead><tr><th>Action</th><th>Mean ensemble selection</th><th>Mean action score</th></tr></thead>
        <tbody>${rows}</tbody>
      </table>
    </div>`;
}

function target4DistributionHtml(target4) {
  const rawValues = {
    q1: target4.p25_calibrated_score,
    median: target4.median_calibrated_score,
    mean: target4.mean_calibrated_score,
    q3: target4.p75_calibrated_score
  };

  if (!Object.values(rawValues).every(
    value => value !== null && value !== undefined && Number.isFinite(Number(value))
  )) {
    return '<p class="section-explainer">No valid Target 4 priority distribution is available for this context.</p>';
  }

  const values = Object.fromEntries(
    Object.entries(rawValues).map(([key, value]) => [key, Number(value)])
  );
  const q1 = clamp100(Math.min(values.q1, values.q3));
  const q3 = clamp100(Math.max(values.q1, values.q3));
  const median = clamp100(values.median);
  const mean = clamp100(values.mean);
  const x = value => 4 + 0.92 * value;
  const aria = `Area-weighted Target 4 distribution: 25th percentile ${fmt(q1)}, median ${fmt(median)}, mean ${fmt(mean)}, and 75th percentile ${fmt(q3)} on a zero to 100 scale.`;

  return `
    <div class="t4-distribution" role="img" aria-label="${escapeHtml(aria)}">
      <div class="distribution-title"><strong>National Target 4 priority</strong><span>0–100</span></div>
      <svg class="iqr-chart" viewBox="0 0 100 44" preserveAspectRatio="none" aria-hidden="true">
        <line class="iqr-axis" x1="4" y1="22" x2="96" y2="22"></line>
        <rect class="iqr-box" x="${x(q1)}" y="12" width="${Math.max(0.8, x(q3) - x(q1))}" height="20" rx="2"></rect>
        <line class="iqr-median" x1="${x(median)}" y1="10" x2="${x(median)}" y2="34"></line>
        <circle class="iqr-mean" cx="${x(mean)}" cy="22" r="2.8"></circle>
        <g class="iqr-ticks">
          <line x1="4" y1="35" x2="4" y2="38"></line><text x="4" y="43">0</text>
          <line x1="50" y1="35" x2="50" y2="38"></line><text x="50" y="43">50</text>
          <line x1="96" y1="35" x2="96" y2="38"></line><text x="96" y="43">100</text>
        </g>
      </svg>
      <div class="iqr-key" aria-hidden="true">
        <span><i class="box-key"></i>IQR (Q1–Q3)</span>
        <span><i class="median-key"></i>Median</span>
        <span><i class="mean-key"></i>Mean</span>
      </div>
      <dl class="distribution-values">
        <div><dt>25th percentile</dt><dd>${fmt(q1)}</dd></div>
        <div><dt>Median</dt><dd>${fmt(median)}</dd></div>
        <div><dt>Mean</dt><dd>${fmt(mean)}</dd></div>
        <div><dt>75th percentile</dt><dd>${fmt(q3)}</dd></div>
      </dl>
    </div>`;
}

function target4Html(target4) {
  return `
    <p class="target4-intro">KM-GBF Target 4 calls for urgent action to halt human-induced extinction and support species recovery. This analysis identifies priority for currently declining threatened and Near Threatened vertebrates using their present importance and projected decline.</p>
    ${target4DistributionHtml(target4)}
    <div class="diagnostic-heading"><strong>Target 4 components</strong><span>National area-weighted means</span></div>
    <div class="diagnostic-grid">
      <div class="diagnostic-card">
        <strong>${fmt(target4.target4_current_importance)}</strong>
        <span>Current conservation importance</span>
        <small>Relative importance for declining CR, EN, VU and NT vertebrates.</small>
      </div>
      <div class="diagnostic-card">
        <strong>${fmt(target4.target4_decline_magnitude)}%</strong>
        <span>Projected richness decline</span>
        <small>Mean proportional decline in risk-weighted richness.</small>
      </div>
      <div class="diagnostic-card diagnostic-card--wide">
        <strong>${fmt(target4.target4_decline_breadth)}%</strong>
        <span> Vertebrate groups with projected decline </span>
        <small>Mean percentage of assessed vertebrate groups projected to decline across the analysed national area and ensemble.</small>
      </div>
    </div>`;
}

function coprioritisationTableHtml(record) {
  const items = Object.values(
    record.coprioritisation || {}
  ).sort(
    (a, b) =>
      Number(
        b.target4_weighted_action_allocation_percent ?? -1
      )
      -
      Number(
        a.target4_weighted_action_allocation_percent ?? -1
      )
  );

  const rows = items.map(item => {
    const share =
      item.target4_weighted_action_allocation_percent;

    const width =
      share === null ||
        share === undefined ||
        !Number.isFinite(Number(share))
        ? 0
        : clamp100(share);

    const meanTarget4 =
      item.mean_target4_score_within_selected_action;

    const aria =
      `${shortAction(item.code)} accounts for ` +
      `${fmt(share)} per cent of national area-weighted ` +
      `Target 4 priority. Mean Target 4 priority where ` +
      `selected is ${fmt(meanTarget4)}.`;

    return `
      <div
        class="coverage-row"
        role="listitem"
        aria-label="${escapeHtml(aria)}"
      >
        <span class="coverage-action">
          <i
            style="background:
              ${catalog.colors[String(item.code)]}"
          ></i>
          ${shortAction(item.code)}
        </span>

        <div class="coverage-track">
          <div
            class="coverage-fill"
            style="
              width: ${width}%;
              background:
                ${catalog.colors[String(item.code)]};
            "
          ></div>
        </div>

        <strong class="coverage-share">
          ${fmt(share)}%
        </strong>

        <span
          class="coverage-score"
          title="Mean Target 4 priority where this action is selected"
        >
          ${fmt(meanTarget4)}
        </span>
      </div>
    `;
  }).join("");

  return `
    <p class="section-explainer">
      Target 4 identifies priority for reducing extinction risk
      and supporting species recovery. The eight actions show the
      conservation responses prioritised in the same landscapes.
      The percentages show how national Target 4 priority is distributed
      among the eight conservation responses. Locations contribute
      according to their area and Target 4 score.
    </p>

    <div
      class="coverage-head"
      aria-hidden="true"
    >
      <span>Action</span>
      <span>Share of national T4 priority</span>
      <span>Share</span>
      <span>Mean T4</span>
    </div>

    <div
      class="coverage-chart"
      role="list"
    >
      ${rows}
    </div>
  `;
}

function comparisonValue(record, metric) {
  if (metric === "agreement") return `${fmt(record.modal_agreement?.mean_percent)}%`;
  if (metric === "leading_area") return `${fmt(record.leading_action_modal_area_percent)}%`;

  const comparison = record.comparison_metrics || {};
  if (metric === "t4_share_action") {
    return comparison.largest_t4_priority_share_action_code == null
      ? "—"
      : `${shortAction(comparison.largest_t4_priority_share_action_code)} · ${fmt(comparison.largest_t4_priority_share_percent)}%`;
  }
  if (metric === "t4_intensity_action") {
    return comparison.highest_mean_t4_priority_action_code == null
      ? "—"
      : `${shortAction(comparison.highest_mean_t4_priority_action_code)} · ${fmt(comparison.highest_mean_t4_priority_score)}`;
  }
  return shortAction(record.leading_action_code);
}

function comparisonTable(metric) {
  const radii = Object.keys(catalog.radiusLabels);
  const ssps = Object.keys(catalog.sspLabels);
  const head = radii.map(radius => `<th>${escapeHtml(catalog.radiusLabels[radius])}</th>`).join("");
  const body = ssps.map(ssp => `
    <tr>
      <td>${escapeHtml(catalog.sspLabels[ssp])}</td>
      ${radii.map(radius => {
    const record = currentCountryData.records.find(
      item => item.ssp === ssp && String(item.radius) === radius
    );
    return `<td>${record ? comparisonValue(record, metric) : "—"}</td>`;
  }).join("")}
    </tr>`).join("");

  return `<table class="comparison-table"><thead><tr><th>Scenario</th>${head}</tr></thead><tbody>${body}</tbody></table>`;
}

function renderCountryPanel() {
  const record = currentRecord();
  if (!record) return;

  const country = currentCountryData.country;
  const agreement = record.modal_agreement || {};
  const target4 = record.target4 || {};
  const code0 = record.code0_modal_area_percent ?? 0;
  const tie = record.tie_modal_area_percent ?? 0;
  const leadingColour = catalog.colors[String(record.leading_action_code)] || "#d55e00";

  els.countryPanel.innerHTML = `
    <span class="eyebrow">NATIONAL BRIEFING · ${escapeHtml(country.WEB_ID)}</span>
    <h2>${escapeHtml(country.ADMIN || country.NAME)}</h2>
    <div class="country-meta">
      <span class="meta-chip">${escapeHtml(country.CONTINENT)}</span>
      <span class="meta-chip">${escapeHtml(country.SUBREGION)}</span>
      <span class="meta-chip">${escapeHtml(country.REGION_WB)}</span>
      <span class="meta-chip">${escapeHtml(country.INCOME_GRP)}</span>
    </div>
    <div class="country-context"><span class="context-label">Selected context</span><strong>${escapeHtml(record.ssp_label)} · ${escapeHtml(record.radius_label)}</strong></div>
    <div class="metric-grid">
      <div class="metric-card"><span class="value">${fmt(record.valid_analysed_area_km2, 0)} km²</span><span class="label">Analysed land area</span></div>
      <div class="metric-card"><span class="value">${fmt(record.valid_analysed_cells, 0)}</span><span class="label">Intersecting analysed 50-km cells</span></div>
      <div class="metric-card"><span class="value">${fmt(agreement.mean_percent)}%</span><span class="label">Mean modal-action agreement</span></div>
      <div class="metric-card"><span class="value">${fmt(code0)}% / ${fmt(tie)}%</span><span class="label">No-positive / tied modal area</span></div>
    </div>

    <section class="brief-section">
      <h3>Leading national action</h3>
      <div class="leading-action" style="border-color:${leadingColour}">
        <strong>${escapeHtml(record.leading_action_label || "No leading action")}</strong>
        <span>${fmt(record.leading_action_modal_area_percent)}% of analysed national area is modal for this action.</span>
      </div>
    </section>

    <section class="brief-section"><h3>Area where each action is modal</h3>${portfolioHtml(record)}</section>
    <section class="brief-section"><h3>Modal-action agreement classes</h3>${agreementHtml(agreement)}</section>
    <section class="brief-section"><h3>Action selection across ensemble members</h3>${actionAllocationTableHtml(record)}</section>
    <section class="brief-section target4-section"><h3>Target 4 conservation priority</h3>${target4Html(target4)}</section>
    <section class="brief-section"><h3>Conservation responses for Target 4</h3>${coprioritisationTableHtml(record)}</section>

    <section class="brief-section">
      <div class="comparison-controls">
        <h3>Across scenarios and radii</h3>
        <select id="comparison-metric" aria-label="Comparison metric">
          <option value="leading">Leading action</option>
          <option value="leading_area">Leading action modal area</option>
          <option value="agreement">Mean modal-action agreement</option>
          <option value="t4_share_action">Largest Target 4 priority share by action</option>
          <option value="t4_intensity_action">Highest mean Target 4 priority by action</option>
        </select>
      </div>
      <div id="comparison-table" class="table-scroll">${comparisonTable("leading")}</div>
    </section>

    <div class="download-row">
      <a class="download-link" href="${escapeHtml(selectedCountry.stats)}" download>Download ${escapeHtml(country.WEB_ID)} JSON</a>
      <a class="download-link" href="${escapeHtml(catalog.countryStatisticsCsv)}" download>Download all-country CSV</a>
    </div>`;

  const comparison = $("comparison-metric");
  comparison.addEventListener("change", () => {
    $("comparison-table").innerHTML = comparisonTable(comparison.value);
  });
}

function searchCountries() {
  const query = normalise(els.search.value);
  els.searchResults.innerHTML = "";
  if (!query) return;

  const matches = countryIndex
    .map(country => {
      const values = [
        country.ADMIN,
        country.NAME,
        country.WEB_ID,
        country.ISO_A3,
        country.ADM0_A3
      ].map(normalise);
      let score = 99;
      if (values.some(value => value === query)) score = 0;
      else if (values.some(value => value.startsWith(query))) score = 1;
      else if (values.some(value => value.includes(query))) score = 2;
      return { country, score };
    })
    .filter(item => item.score < 99)
    .sort((a, b) => a.score - b.score || String(a.country.ADMIN).localeCompare(String(b.country.ADMIN)))
    .slice(0, 7);

  if (!matches.length) {
    els.searchResults.textContent = "No country found.";
    return;
  }

  matches.forEach(({ country }) => {
    const button = document.createElement("button");
    button.type = "button";
    button.className = "search-result";
    button.textContent = `${country.ADMIN || country.NAME} · ${country.WEB_ID}`;
    button.addEventListener("click", () => selectCountry(country.WEB_ID));
    els.searchResults.appendChild(button);
  });
}

async function initialise() {
  try {
    setStatus("Loading eight-action catalogue…");

    const catalogResponse = await fetch(`catalog_png.json?v=${Date.now()}`, { cache: "no-store" });
    if (!catalogResponse.ok) throw new Error(`catalogue HTTP ${catalogResponse.status}`);
    catalog = await catalogResponse.json();

    if (!String(catalog.schemaVersion || "").startsWith("4.")) {
      throw new Error(`unsupported catalogue schema ${catalog.schemaVersion}`);
    }
    if (catalog.framework !== "eight_conservation_actions_plus_cross_cutting_target4") {
      throw new Error("catalogue does not describe the eight-action + cross-cutting Target 4 framework");
    }

    const countryResponse = await fetch(`${catalog.countryIndex}?v=${Date.now()}`, { cache: "no-store" });
    if (!countryResponse.ok) throw new Error(`country index HTTP ${countryResponse.status}`);
    const indexPayload = await countryResponse.json();
    countryIndex = indexPayload.countries || [];

    setOptions(els.ssp, Object.keys(catalog.sspLabels), value => catalog.sspLabels[value]);
    setOptions(els.radius, Object.keys(catalog.radiusLabels), value => catalog.radiusLabels[value]);
    els.ssp.value = "ssp126";
    els.radius.value = "6";

    countrySource = new ol.source.Vector({
      url: catalog.countryBoundaries,
      format: new ol.format.GeoJSON({
        dataProjection: "EPSG:8857",
        featureProjection: "EPSG:8857"
      })
    });

    countriesLayer = new ol.layer.Vector({
      source: countrySource,
      style: [
        new ol.style.Style({
          fill: new ol.style.Fill({ color: "rgba(255,255,255,0)" }),
          stroke: new ol.style.Stroke({ color: "rgba(255,255,255,.72)", width: 2.2 })
        }),
        new ol.style.Style({
          fill: new ol.style.Fill({ color: "rgba(255,255,255,0)" }),
          stroke: new ol.style.Stroke({ color: "rgba(31,41,55,.78)", width: 0.9 })
        })
      ],
      zIndex: 20
    });
    map.addLayer(countriesLayer);

    refreshContext();
    globalView();

    els.ssp.addEventListener("change", refreshContext);
    els.radius.addEventListener("change", refreshContext);
    els.layer.addEventListener("change", showLayer);
    els.opacity.addEventListener("input", () => {
      if (rasterLayer) rasterLayer.setOpacity(Number(els.opacity.value));
      els.opacityValue.textContent = `${Math.round(Number(els.opacity.value) * 100)}%`;
    });
    els.search.addEventListener("input", searchCountries);
    els.search.addEventListener("keydown", event => {
      if (event.key === "Enter") searchCountries();
    });
    els.searchButton.addEventListener("click", searchCountries);
    els.global.addEventListener("click", globalView);
    els.clear.addEventListener("click", clearCountry);
    els.kenya.addEventListener("click", () => selectCountry("KEN"));

    map.on("singleclick", event => {
      const feature = map.forEachFeatureAtPixel(event.pixel, item => item, {
        layerFilter: layer => layer === countriesLayer,
        hitTolerance: 4
      });
      if (feature) {
        const iso3 = String(feature.get("WEB_ID") || "");
        if (iso3) selectCountry(iso3, { fit: false });
      }
    });

    countrySource.on("change", () => {
      if (countrySource.getState() === "ready" && !selectedCountry) {
        const target = indexPayload.defaultCountry || "KEN";
        if (countryFeature(target)) selectCountry(target, { fit: true });
      }
    });

    setStatus(`Ready · ${publicLayersForContext().length} public layers in this context · ${countryIndex.length} countries`);
  } catch (error) {
    console.error(error);
    setStatus(`Viewer initialisation failed: ${error.message}`, true);
  }
}

initialise();
