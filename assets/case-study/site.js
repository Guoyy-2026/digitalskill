(() => {
  const data = window.CASE_STUDY_DATA;
  if (!data) return;

  const colors = {
    early: "#4361ee",
    "early mid-season": "#1f9d78",
    "mid-season": "#d68a1f",
    "mid-season late": "#d94d5c",
    late: "#7b61ff",
  };

  const statusLabels = {
    matched: "一致",
    equivalent: "等价",
    source_version_difference: "来源版本差异",
    different: "不一致",
    matched_at_published_precision: "按原文精度一致",
  };

  const checkLabels = {
    analytical_observations: "分析观测数",
    analytical_trials: "试验分层数",
    analytical_cultivars: "品种数",
    high_yielders_before_outlier: "高产样本（离群点前）",
    multivariate_outliers: "多变量离群点",
    high_yielders_after_outlier: "高产样本（离群点后）",
    high_yield_mean: "高产组平均产量",
    low_yield_mean: "低产组平均产量",
    dbscan_dense_groups: "DBSCAN 密度簇",
    imputation_max_abs_difference: "插补最大绝对差",
    clr_max_abs_difference: "CLR 最大绝对差",
    vegan_rclr_vs_published_clr: "vegan rclr 与原文 CLR",
    high_yield_median_clr_max_abs_difference: "S2 品种中位数最大差",
    true_negative_reference_means_max_abs_difference: "S3 参考均值最大差",
    true_negative_specimens: "True negatives",
    perturbation_aitchison_distance: "扰动示例 Aitchison 距离",
    perturbation_components_rounding_match: "扰动向量原文精度",
  };

  const toRows = (value) => {
    if (Array.isArray(value)) return value;
    if (!value || typeof value !== "object") return [];
    const keys = Object.keys(value);
    if (!keys.length) return [];
    const lengths = keys
      .map((key) => (Array.isArray(value[key]) ? value[key].length : null))
      .filter((length) => length !== null);
    if (!lengths.length || new Set(lengths).size !== 1) return [];
    return Array.from({ length: lengths[0] }, (_, index) =>
      Object.fromEntries(keys.map((key) => [key, value[key][index]])),
    );
  };

  const format = (value, digits = 2) => {
    const number = Number(value);
    if (!Number.isFinite(number)) return "—";
    return number.toLocaleString("zh-CN", {
      maximumFractionDigits: digits,
      minimumFractionDigits: digits,
    });
  };

  const escapeHtml = (value) =>
    String(value ?? "")
      .replaceAll("&", "&amp;")
      .replaceAll("<", "&lt;")
      .replaceAll(">", "&gt;")
      .replaceAll('"', "&quot;");

  // Theme toggle
  const themeButton = document.querySelector("#theme-toggle");
  const savedTheme = localStorage.getItem("digitalskill-case-theme");
  if (savedTheme === "dark") document.documentElement.dataset.theme = "dark";
  themeButton?.addEventListener("click", () => {
    const next =
      document.documentElement.dataset.theme === "dark" ? "light" : "dark";
    if (next === "dark") {
      document.documentElement.dataset.theme = "dark";
    } else {
      delete document.documentElement.dataset.theme;
    }
    localStorage.setItem("digitalskill-case-theme", next);
  });

  // Missingness audit
  const missingRows = toRows(data.preprocessing?.missing_audit);
  const maxMissing = Math.max(
    1,
    ...missingRows.map((row) => Number(row.row_count) || 0),
  );
  const missingChart = document.querySelector("#missing-chart");
  if (missingChart) {
    missingChart.innerHTML = missingRows
      .map((row) => {
        const count = Number(row.row_count) || 0;
        const width = (count / maxMissing) * 100;
        return `
          <div class="bar-row">
            <span>缺失 ${escapeHtml(row.missing_components)} 项</span>
            <div class="bar-track"><div class="bar-fill" style="width:${width}%"></div></div>
            <strong>${count.toLocaleString("zh-CN")}</strong>
          </div>`;
      })
      .join("");
  }

  // Reproduction checks
  const checksBody = document.querySelector("#checks-body");
  const checkRows = toRows(data.checks);
  if (checksBody) {
    checksBody.innerHTML = checkRows
      .map((row) => {
        const status = String(row.status || "different");
        return `
          <tr>
            <td><strong>${escapeHtml(checkLabels[row.item] || row.item)}</strong></td>
            <td>${escapeHtml(row.published)}</td>
            <td>${escapeHtml(row.reproduced)}</td>
            <td><span class="status status-${escapeHtml(status)}">${escapeHtml(statusLabels[status] || status)}</span></td>
            <td>${escapeHtml(row.note)}</td>
          </tr>`;
      })
      .join("");
  }

  // PCA explorer
  const sites = toRows(data.pca?.sites);
  const loadings = toRows(data.pca?.loadings);
  const variance = toRows(data.pca?.variance);
  const filterBox = document.querySelector("#maturity-filters");
  const pcaSvg = document.querySelector("#pca-svg");
  const pcaCount = document.querySelector("#pca-count");
  const tooltip = document.querySelector("#pca-tooltip");
  const chartBox = document.querySelector("#pca-chart");
  const activeMaturity = new Set(Object.keys(colors));

  const maturityOrder = Object.keys(colors);
  if (filterBox) {
    filterBox.innerHTML = maturityOrder
      .map((maturity) => {
        const count = sites.filter((site) => site.Maturity5 === maturity).length;
        return `
          <button class="filter-button active" type="button" data-maturity="${escapeHtml(maturity)}" aria-pressed="true">
            <span class="filter-dot" style="background:${colors[maturity]}"></span>
            ${escapeHtml(maturity)} · ${count}
          </button>`;
      })
      .join("");

    filterBox.addEventListener("click", (event) => {
      const button = event.target.closest("[data-maturity]");
      if (!button) return;
      const maturity = button.dataset.maturity;
      if (activeMaturity.has(maturity)) {
        activeMaturity.delete(maturity);
      } else {
        activeMaturity.add(maturity);
      }
      button.classList.toggle("active", activeMaturity.has(maturity));
      button.setAttribute("aria-pressed", String(activeMaturity.has(maturity)));
      renderPca();
    });
  }

  const svgWidth = 900;
  const svgHeight = 580;
  const margin = { top: 28, right: 28, bottom: 62, left: 70 };
  const xExtent = [
    Math.min(...sites.map((site) => Number(site.PC1))),
    Math.max(...sites.map((site) => Number(site.PC1))),
  ];
  const yExtent = [
    Math.min(...sites.map((site) => Number(site.PC2))),
    Math.max(...sites.map((site) => Number(site.PC2))),
  ];
  const pad = (extent, ratio = 0.08) => {
    const span = extent[1] - extent[0] || 1;
    return [extent[0] - span * ratio, extent[1] + span * ratio];
  };
  const xDomain = pad(xExtent);
  const yDomain = pad(yExtent);
  const xScale = (value) =>
    margin.left +
    ((value - xDomain[0]) / (xDomain[1] - xDomain[0])) *
      (svgWidth - margin.left - margin.right);
  const yScale = (value) =>
    svgHeight -
    margin.bottom -
    ((value - yDomain[0]) / (yDomain[1] - yDomain[0])) *
      (svgHeight - margin.top - margin.bottom);

  const ticks = (domain, count = 5) =>
    Array.from(
      { length: count },
      (_, index) => domain[0] + ((domain[1] - domain[0]) * index) / (count - 1),
    );

  const renderPca = () => {
    if (!pcaSvg || !sites.length) return;
    const activeSites = sites.filter((site) => activeMaturity.has(site.Maturity5));
    const xTicks = ticks(xDomain);
    const yTicks = ticks(yDomain);
    const grid = [
      ...xTicks.map(
        (tick) =>
          `<line x1="${xScale(tick)}" y1="${margin.top}" x2="${xScale(tick)}" y2="${svgHeight - margin.bottom}" stroke="currentColor" stroke-opacity=".09"/>` +
          `<text x="${xScale(tick)}" y="${svgHeight - 31}" text-anchor="middle" fill="currentColor" fill-opacity=".56" font-size="11">${format(tick, 2)}</text>`,
      ),
      ...yTicks.map(
        (tick) =>
          `<line x1="${margin.left}" y1="${yScale(tick)}" x2="${svgWidth - margin.right}" y2="${yScale(tick)}" stroke="currentColor" stroke-opacity=".09"/>` +
          `<text x="${margin.left - 10}" y="${yScale(tick) + 4}" text-anchor="end" fill="currentColor" fill-opacity=".56" font-size="11">${format(tick, 2)}</text>`,
      ),
    ].join("");

    const points = activeSites
      .map((site, index) => {
        const sourceIndex = sites.indexOf(site);
        return `<circle data-index="${sourceIndex}" cx="${xScale(Number(site.PC1)).toFixed(2)}" cy="${yScale(Number(site.PC2)).toFixed(2)}" r="3" fill="${colors[site.Maturity5] || "#777"}" fill-opacity=".48" stroke="#fff" stroke-opacity=".25" stroke-width=".5"/>`;
      })
      .join("");

    const centroids = maturityOrder
      .filter((maturity) => activeMaturity.has(maturity))
      .map((maturity) => {
        const group = activeSites.filter((site) => site.Maturity5 === maturity);
        if (!group.length) return "";
        const meanX =
          group.reduce((sum, site) => sum + Number(site.PC1), 0) / group.length;
        const meanY =
          group.reduce((sum, site) => sum + Number(site.PC2), 0) / group.length;
        return `<path d="M0,-7 L7,0 L0,7 L-7,0 Z" transform="translate(${xScale(meanX)},${yScale(meanY)})" fill="${colors[maturity]}" stroke="#fff" stroke-width="2"/>`;
      })
      .join("");

    const pc1 = variance[0] ? Number(variance[0].proportion) * 100 : 0;
    const pc2 = variance[1] ? Number(variance[1].proportion) * 100 : 0;

    pcaSvg.innerHTML = `
      ${grid}
      <line x1="${margin.left}" y1="${svgHeight - margin.bottom}" x2="${svgWidth - margin.right}" y2="${svgHeight - margin.bottom}" stroke="currentColor" stroke-opacity=".35"/>
      <line x1="${margin.left}" y1="${margin.top}" x2="${margin.left}" y2="${svgHeight - margin.bottom}" stroke="currentColor" stroke-opacity=".35"/>
      <text x="${(margin.left + svgWidth - margin.right) / 2}" y="${svgHeight - 8}" text-anchor="middle" fill="currentColor" font-size="12" font-weight="700">PC1 (${format(pc1, 1)}%)</text>
      <text x="18" y="${(margin.top + svgHeight - margin.bottom) / 2}" transform="rotate(-90 18 ${(margin.top + svgHeight - margin.bottom) / 2})" text-anchor="middle" fill="currentColor" font-size="12" font-weight="700">PC2 (${format(pc2, 1)}%)</text>
      ${points}
      ${centroids}
    `;

    if (pcaCount) {
      pcaCount.textContent = `${activeSites.length.toLocaleString("zh-CN")} / ${sites.length.toLocaleString("zh-CN")} 个高产样本`;
    }
  };

  pcaSvg?.addEventListener("pointermove", (event) => {
    const circle = event.target.closest("circle[data-index]");
    if (!circle || !tooltip || !chartBox) {
      tooltip?.classList.remove("visible");
      return;
    }
    const site = sites[Number(circle.dataset.index)];
    const box = chartBox.getBoundingClientRect();
    tooltip.innerHTML = `
      <strong>${escapeHtml(site.Cultivar)}</strong><br />
      ${escapeHtml(site.Maturity5)}<br />
      产量：${format(site.RendVendable, 2)} Mg ha<sup>-1</sup><br />
      PC1：${format(site.PC1, 3)}<br />
      PC2：${format(site.PC2, 3)}<br />
      样本：${escapeHtml(site.sample_id)}
    `;
    tooltip.style.left = `${event.clientX - box.left}px`;
    tooltip.style.top = `${event.clientY - box.top}px`;
    tooltip.classList.add("visible");
  });
  pcaSvg?.addEventListener("pointerleave", () =>
    tooltip?.classList.remove("visible"),
  );

  // Variance and loadings
  const varianceBox = document.querySelector("#pca-variance");
  if (varianceBox) {
    varianceBox.innerHTML = variance
      .slice(0, 5)
      .map(
        (row) => `
          <div class="variance-row">
            <strong>${escapeHtml(row.axis)}</strong>
            <div class="mini-track"><span style="width:${Math.min(100, Number(row.proportion) * 100)}%"></span></div>
            <span>${format(Number(row.proportion) * 100, 1)}%</span>
          </div>`,
      )
      .join("");
  }

  const loadingsBox = document.querySelector("#pca-loadings");
  if (loadingsBox) {
    loadingsBox.innerHTML = loadings
      .map(
        (row) => `
          <div class="loading-row">
            <strong>${escapeHtml(row.component).replace("clr_", "")}</strong>
            <span>PC1 ${format(row.PC1, 2)}</span>
            <span>PC2 ${format(row.PC2, 2)}</span>
          </div>`,
      )
      .join("");
  }
  renderPca();

  // Cultivar table
  const cultivarRows = toRows(data.cultivarCentroids);
  const cutoffRows = toRows(data.yieldCutoffs);
  const cutoffMap = new Map(
    cutoffRows.map((row) => [row.Cultivar, Number(row.yield_cutoff)]),
  );
  cultivarRows.forEach((row) =>
    Object.defineProperty(row, "yield_cutoff", {
      value: cutoffMap.get(row.Cultivar),
      enumerable: true,
    }),
  );
  let cultivarSort = { key: "Cultivar", direction: 1 };
  let cultivarSearch = "";
  const cultivarBody = document.querySelector("#cultivar-body");
  const cultivarCount = document.querySelector("#cultivar-count");
  const cultivarSearchInput = document.querySelector("#cultivar-search");

  const renderCultivars = () => {
    if (!cultivarBody) return;
    const filtered = cultivarRows
      .filter((row) =>
        `${row.Cultivar} ${row.Maturity5}`
          .toLowerCase()
          .includes(cultivarSearch.toLowerCase()),
      )
      .sort((first, second) => {
        const a = first[cultivarSort.key];
        const b = second[cultivarSort.key];
        if (typeof a === "number" && typeof b === "number") {
          return (a - b) * cultivarSort.direction;
        }
        return (
          String(a ?? "").localeCompare(String(b ?? ""), "zh-CN") *
          cultivarSort.direction
        );
      });

    cultivarBody.innerHTML = filtered
      .map(
        (row) => `
          <tr>
            <td><strong>${escapeHtml(row.Cultivar)}</strong></td>
            <td>${escapeHtml(row.Maturity5)}</td>
            <td>${format(row.clr_N, 2)}</td>
            <td>${format(row.clr_P, 2)}</td>
            <td>${format(row.clr_K, 2)}</td>
            <td>${format(row.clr_Ca, 2)}</td>
            <td>${format(row.clr_Mg, 2)}</td>
            <td>${format(row.clr_Fv, 2)}</td>
            <td>${format(row.yield_cutoff, 1)}</td>
          </tr>`,
      )
      .join("");
    if (cultivarCount) {
      cultivarCount.textContent = `${filtered.length} / ${cultivarRows.length} 个品种`;
    }
  };

  cultivarSearchInput?.addEventListener("input", () => {
    cultivarSearch = cultivarSearchInput.value.trim();
    renderCultivars();
  });

  document.querySelectorAll(".sort-button").forEach((button) => {
    button.addEventListener("click", () => {
      const key = button.dataset.sort;
      cultivarSort =
        cultivarSort.key === key
          ? { key, direction: cultivarSort.direction * -1 }
          : { key, direction: key === "Cultivar" ? 1 : -1 };
      renderCultivars();
    });
  });
  renderCultivars();

  // Skill metrics
  const permanovaRows = toRows(data.skill_extension?.permanova);
  const permanova = permanovaRows.find((row) => row.term === "Maturity5");
  const dispersionRows = toRows(data.skill_extension?.dispersion);
  const dispersion = dispersionRows.find((row) => row.term === "Groups");
  const metricsBox = document.querySelector("#skill-metrics");
  if (metricsBox && permanova && dispersion) {
    metricsBox.innerHTML = `
      <article class="metric-card"><small>PERMANOVA R²</small><strong>${format(Number(permanova.R2) * 100, 2)}%</strong><span>成熟期解释的 Aitchison 距离平方和比例</span></article>
      <article class="metric-card"><small>PERMANOVA F</small><strong>${format(permanova.F, 2)}</strong><span>${escapeHtml(permanova.Df)} 个组自由度，47 个品种中心，999 次置换</span></article>
      <article class="metric-card"><small>PERMANOVA p</small><strong>${format(permanova.p_value, 3)}</strong><span>未检出成熟期类别间的组成中心差异</span></article>
      <article class="metric-card"><small>DISPERSION p</small><strong>${format(dispersion.p_value, 3)}</strong><span>未检出成熟期类别间的离散度差异</span></article>
    `;
  }

  // Perturbation table
  const perturbationBody = document.querySelector("#perturbation-body");
  const perturbationRows = toRows(data.perturbation?.components);
  if (perturbationBody) {
    perturbationBody.innerHTML = perturbationRows
      .map(
        (row) => `
          <tr>
            <td><strong>${escapeHtml(row.vector)}</strong></td>
            <td>${format(row.N, 4)}</td>
            <td>${format(row.P, 4)}</td>
            <td>${format(row.K, 4)}</td>
            <td>${format(row.Ca, 4)}</td>
            <td>${format(row.Mg, 4)}</td>
            <td>${format(row.Fv, 4)}</td>
          </tr>`,
      )
      .join("");
  }
})();
