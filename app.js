(() => {
  // Amino acid chemical dictionary
  const AA_INFO = {
    L: { name: 'Leu 亮氨酸', type: 'hydrophobic', colorVar: '--hydrophobic', desc: '疏水' },
    I: { name: 'Ile 异亮氨酸', type: 'hydrophobic', colorVar: '--hydrophobic', desc: '疏水' },
    V: { name: 'Val 缬氨酸', type: 'hydrophobic', colorVar: '--hydrophobic', desc: '疏水' },
    F: { name: 'Phe 苯丙氨酸', type: 'hydrophobic', colorVar: '--hydrophobic', desc: '芳香疏水' },
    A: { name: 'Ala 丙氨酸', type: 'hydrophobic', colorVar: '--hydrophobic', desc: '小疏水' },
    K: { name: 'Lys 赖氨酸', type: 'positive', colorVar: '--positive', desc: '正电亲水' },
    R: { name: 'Arg 精氨酸', type: 'positive', colorVar: '--positive', desc: '正电亲水' },
    D: { name: 'Asp 天冬氨酸', type: 'negative', colorVar: '--negative', desc: '负电亲水' },
    E: { name: 'Glu 谷氨酸', type: 'negative', colorVar: '--negative', desc: '负电亲水' },
    S: { name: 'Ser 丝氨酸', type: 'polar', colorVar: '--polar', desc: '极性不带电' },
    T: { name: 'Thr 苏氨酸', type: 'polar', colorVar: '--polar', desc: '极性不带电' },
    N: { name: 'Asn 天冬酰胺', type: 'polar', colorVar: '--polar', desc: '极性氢键' },
    Q: { name: 'Gln 谷氨酰胺', type: 'polar', colorVar: '--polar', desc: '极性氢键' },
    G: { name: 'Gly 甘氨酸', type: 'special', colorVar: '--special', desc: '高柔性转角' },
    P: { name: 'Pro 脯氨酸', type: 'special', colorVar: '--special', desc: '刚性转角' }
  };

  // Base logit profiles by structural microenvironment role
  const ROLE_PROFILES = {
    core: {
      label: '内核疏水区 (Buried Core)',
      explain: '被大量邻居紧邻包围、远离水分子，GNN 强烈偏好疏水侧链（Leu/Ile/Val/Phe）以形成稳定的疏水核心。',
      logits: { L: 3.4, I: 3.1, V: 2.9, F: 2.5, A: 1.9, S: 0.4, T: 0.3, K: -1.4, E: -1.5, D: -1.6, G: -0.6 }
    },
    surface: {
      label: '水暴露表面 (Exposed Surface)',
      explain: '面向水相溶剂、空间邻居较少，GNN 倾向分配带电与极性亲水残基（Lys/Glu/Arg/Asp/Gln）以提高蛋白溶解度。',
      logits: { K: 3.1, E: 3.0, R: 2.6, D: 2.5, Q: 2.3, N: 2.0, S: 1.8, A: 0.9, L: -1.2, I: -1.5, F: -1.6 }
    },
    turn: {
      label: '紧致转角区 (Tight Turn)',
      explain: '主链二面角 (φ, ψ) 急剧弯曲，GNN 识别到高曲率几何特征，强烈推荐柔性甘氨酸 (Gly)、脯氨酸 (Pro) 或短极性残基。',
      logits: { G: 3.5, P: 2.9, N: 2.3, D: 2.1, S: 1.9, T: 1.4, K: 0.8, A: 0.5, L: -1.3, V: -1.4 }
    },
    pocket_neg: {
      label: '结合口袋 · 正电配体互补位',
      explain: '跨界面边显示邻近带正电的靶标配体，GNN 通过边更新推理出需要负电残基（Asp/Glu）或极性氢键形成静电互补。',
      logits: { D: 3.5, E: 3.2, N: 2.4, Q: 2.2, S: 1.8, T: 1.5, A: 0.4, K: -2.0, R: -2.1, L: -1.0 }
    },
    pocket_hydro: {
      label: '结合口袋 · 疏水锚定位',
      explain: '紧贴配体的非极性芳香环，GNN 优先安排 Phe/Leu/Ile/Val 构成紧密的范德华与疏水贴合界面。',
      logits: { F: 3.4, L: 3.1, I: 2.8, V: 2.5, A: 1.6, T: 0.7, S: 0.3, D: -1.5, K: -1.7 }
    }
  };

  // Generate 3D coordinates for 3 protein design motifs
  function buildMotif(motifKey) {
    const nodes = [];
    let ligand = null;

    if (motifKey === 'helix') {
      // Two antiparallel alpha-helices packed into a mini 2-helix bundle (16 residues)
      for (let i = 0; i < 8; i++) {
        const theta = i * 1.74; // ~100 deg per residue
        const x = -1.75 + Math.cos(theta) * 0.95;
        const y = (i - 3.5) * 0.62;
        const z = Math.sin(theta) * 0.95;
        const inward = Math.cos(theta) > 0.15;
        nodes.push({ id: i, x, y, z, role: inward ? 'core' : 'surface' });
      }
      for (let i = 0; i < 8; i++) {
        const idx = 8 + i;
        const theta = i * 1.74 + Math.PI;
        const x = 1.75 + Math.cos(theta) * 0.95;
        const y = (3.5 - i) * 0.62;
        const z = Math.sin(theta) * 0.95;
        const inward = Math.cos(theta) < -0.15;
        let role = inward ? 'core' : 'surface';
        if (i === 0) role = 'turn';
        nodes.push({ id: idx, x, y, z, role });
      }
      nodes[7].role = 'turn';
    } else if (motifKey === 'hairpin') {
      // Antiparallel beta-hairpin (16 residues)
      for (let i = 0; i < 7; i++) {
        const x = -1.25 + (i % 2 === 0 ? 0.18 : -0.18);
        const y = (i - 3) * 0.85;
        const z = (i % 2 === 0 ? 0.45 : -0.45);
        const role = (i % 2 === 0) ? 'core' : 'surface';
        nodes.push({ id: i, x, y, z, role });
      }
      // Tight beta-turn
      nodes.push({ id: 7, x: -0.45, y: 3.25, z: 0.35, role: 'turn' });
      nodes.push({ id: 8, x: 0.45, y: 3.25, z: -0.35, role: 'turn' });
      for (let i = 0; i < 7; i++) {
        const idx = 9 + i;
        const x = 1.25 + (i % 2 === 0 ? -0.18 : 0.18);
        const y = (3 - i) * 0.85;
        const z = (i % 2 === 0 ? 0.45 : -0.45);
        const role = (i % 2 === 0) ? 'core' : 'surface';
        nodes.push({ id: idx, x, y, z, role });
      }
    } else {
      // Binding pocket wrapping around a central ligand (16 residues)
      ligand = { x: 0, y: 0, z: 0, label: '靶标配体 (+)' };
      for (let i = 0; i < 16; i++) {
        const t = i / 15;
        const angle = -Math.PI * 0.82 + t * Math.PI * 1.64;
        const radius = 2.4 + Math.sin(i * 1.3) * 0.32;
        const x = Math.cos(angle) * radius;
        const y = Math.sin(angle) * radius * 0.9;
        const z = Math.sin(i * 1.5) * 1.15;
        let role = 'surface';
        if (i === 4 || i === 7 || i === 11) role = 'pocket_neg';
        else if (i === 2 || i === 6 || i === 9 || i === 13) role = 'pocket_hydro';
        else if (i === 0 || i === 15) role = 'turn';
        nodes.push({ id: i, x, y, z, role });
      }
    }

    return { nodes, ligand };
  }

  // State
  let motifKey = 'helix';
  let knnK = 4;
  let temperature = 0.2;
  let stage = 0; // 0: Graph, 1: Edge Update, 2: Node Update, 3: Autoregressive Decode
  let selectedIdx = 2;
  let nodes = [];
  let edges = [];
  let ligand = null;
  let decodedSeq = []; // array of AA chars or null
  let decodedConf = [];
  let decodeTimer = null;
  let autoPlayTimers = [];

  // 3D Camera
  let rotY = 0.45;
  let rotX = 0.28;
  let isDragging = false;
  let lastMouse = { x: 0, y: 0 };
  let animTime = 0;
  let projectedNodes = [];

  // DOM refs
  const canvas = document.getElementById('protein-canvas');
  const ctx = canvas.getContext('2d');
  const knnSlider = document.getElementById('knn-slider');
  const knnVal = document.getElementById('knn-val');
  const tempSlider = document.getElementById('temp-slider');
  const tempVal = document.getElementById('temp-val');
  const stageStatusPill = document.getElementById('stage-status-pill');
  const stageTitle = document.getElementById('stage-title');
  const stageExplain = document.getElementById('stage-explain');
  const stageFormula = document.getElementById('stage-formula');
  const selectedBadge = document.getElementById('selected-badge');
  const envTag = document.getElementById('env-tag');
  const envDetail = document.getElementById('env-detail');
  const probList = document.getElementById('prob-list');
  const seqStrip = document.getElementById('seq-strip');
  const decodeProgress = document.getElementById('decode-progress');
  const metricCore = document.getElementById('metric-core');
  const metricConf = document.getElementById('metric-conf');
  const metricDdg = document.getElementById('metric-ddg');
  const themeToggle = document.getElementById('theme-toggle');

  function getCSSVar(name) {
    return getComputedStyle(document.body).getPropertyValue(name).trim();
  }

  function dist3D(a, b) {
    return Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
  }

  function buildKNNGraph() {
    const edgeMap = new Map();
    for (let i = 0; i < nodes.length; i++) {
      const dists = [];
      for (let j = 0; j < nodes.length; j++) {
        if (i === j) continue;
        dists.push({ j, d: dist3D(nodes[i], nodes[j]) });
      }
      dists.sort((a, b) => a.d - b.d);
      const topK = dists.slice(0, knnK);
      for (const item of topK) {
        const a = Math.min(i, item.j);
        const b = Math.max(i, item.j);
        const key = `${a}-${b}`;
        if (!edgeMap.has(key)) {
          // Convert arbitrary unit to realistic Angstroms (~3.8 Å between sequential Cα)
          edgeMap.set(key, { u: a, v: b, distA: (item.d * 3.1).toFixed(1) });
        }
      }
    }
    edges = Array.from(edgeMap.values());
  }

  function getProbsForRole(role, temp) {
    const profile = ROLE_PROFILES[role] || ROLE_PROFILES.surface;
    const entries = Object.entries(profile.logits);
    const maxL = Math.max(...entries.map(([, v]) => v));
    const exps = entries.map(([aa, v]) => [aa, Math.exp((v - maxL) / Math.max(temp, 0.08))]);
    const sum = exps.reduce((acc, [, e]) => acc + e, 0);
    return exps
      .map(([aa, e]) => ({ aa, prob: e / sum }))
      .sort((a, b) => b.prob - a.prob);
  }

  function sampleFromProbs(probs) {
    let r = Math.random();
    for (const item of probs) {
      r -= item.prob;
      if (r <= 0) return item;
    }
    return probs[0];
  }

  function clearTimers() {
    if (decodeTimer) clearInterval(decodeTimer);
    decodeTimer = null;
    autoPlayTimers.forEach(t => clearTimeout(t));
    autoPlayTimers = [];
  }

  function resetMotif(newMotif) {
    clearTimers();
    motifKey = newMotif;
    const built = buildMotif(motifKey);
    nodes = built.nodes;
    ligand = built.ligand;
    selectedIdx = Math.min(selectedIdx, nodes.length - 1);
    decodedSeq = new Array(nodes.length).fill(null);
    decodedConf = new Array(nodes.length).fill(0);
    buildKNNGraph();
    if (stage === 3) {
      startDecoding(false);
    } else {
      updateUI();
    }
  }

  function startDecoding(animated = true) {
    clearTimers();
    decodedSeq = new Array(nodes.length).fill(null);
    decodedConf = new Array(nodes.length).fill(0);

    if (!animated) {
      for (let i = 0; i < nodes.length; i++) {
        const probs = getProbsForRole(nodes[i].role, temperature);
        const picked = sampleFromProbs(probs);
        decodedSeq[i] = picked.aa;
        decodedConf[i] = picked.prob;
      }
      updateUI();
      return;
    }

    let cur = 0;
    updateUI();
    decodeTimer = setInterval(() => {
      if (cur >= nodes.length) {
        clearInterval(decodeTimer);
        decodeTimer = null;
        return;
      }
      selectedIdx = cur;
      const probs = getProbsForRole(nodes[cur].role, temperature);
      const picked = sampleFromProbs(probs);
      decodedSeq[cur] = picked.aa;
      decodedConf[cur] = picked.prob;
      cur++;
      updateUI();
    }, 190);
  }

  function setStage(newStage, animateDecode = true) {
    clearTimers();
    stage = newStage;
    document.querySelectorAll('.stage-btn').forEach(btn => {
      btn.classList.toggle('active', Number(btn.dataset.stage) === stage);
    });
    if (stage < 3) {
      decodedSeq = new Array(nodes.length).fill(null);
      decodedConf = new Array(nodes.length).fill(0);
      updateUI();
    } else {
      startDecoding(animateDecode);
    }
  }

  function updateUI() {
    const stageMeta = [
      {
        pill: '阶段 0 · 3D 空间构图',
        title: '阶段 0：构建三维 k-NN 蛋白质图',
        explain: `当前以每个残基的 Cα 原子为节点，连接三维空间最近的 k = ${knnK} 个邻居，共形成 ${edges.length} 条空间边。此时所有残基的氨基酸身份都被掩码 [MASK]，网络只能看到纯三维骨架几何。`,
        formula: 'G = (V, E),  e_ij = [ RBF(‖x_i - x_j‖) ‖ 局部相对朝向 ‖ |i - j| ]'
      },
      {
        pill: '阶段 1 · 边更新 (Edge Update)',
        title: '阶段 1：边更新 — 精修成对残基微环境',
        explain: '观察画布中沿连边向中点汇聚的脉冲！每条边融合两端残基状态与距离/朝向特征，动态评估两残基之间是紧密疏水堆积、氢键配对还是空间阻挡。',
        formula: 'e_ij^(l+1) = LayerNorm( e_ij^(l) + MLP([ h_i ‖ e_ij ‖ h_j ]) )'
      },
      {
        pill: '阶段 2 · 点更新 (Node Update)',
        title: '阶段 2：点更新 — 残基感知局部结构角色',
        explain: '脉冲从空间邻居流向目标残基！每个残基聚合周围更新后的边消息，准确识别自己处于“疏水内核”、“水暴露表面”、“转角”还是“结合口袋”。',
        formula: 'h_i^(l+1) = LayerNorm( h_i^(l) + Σ_{j∈N(i)} MLP([ h_i ‖ e_ij^(l+1) ‖ h_j ]) )'
      },
      {
        pill: '阶段 3 · 自回归序列解码',
        title: '阶段 3：ProteinMPNN 自回归序列生成',
        explain: `解码器按顺序逐位预测 20 种氨基酸概率分布并按温度 T = ${temperature.toFixed(1)} 采样。已生成的氨基酸会立刻作为上下文通过边传递给尚未解码的邻居，保证全局侧链互补！`,
        formula: 'P(s_i | s_<i, G) = Softmax( W · h_i^(dec) / T )'
      }
    ];

    const meta = stageMeta[stage];
    stageStatusPill.textContent = meta.pill;
    stageTitle.textContent = meta.title;
    stageExplain.textContent = meta.explain;
    stageFormula.textContent = meta.formula;

    // Selected residue inspector
    const node = nodes[selectedIdx];
    const roleInfo = ROLE_PROFILES[node.role];
    const nbrEdges = edges.filter(e => e.u === selectedIdx || e.v === selectedIdx);
    const avgDist = nbrEdges.length
      ? (nbrEdges.reduce((a, e) => a + parseFloat(e.distA), 0) / nbrEdges.length).toFixed(1)
      : '--';

    selectedBadge.textContent = `残基 #${selectedIdx + 1}` + (decodedSeq[selectedIdx] ? ` → ${decodedSeq[selectedIdx]}` : ' [MASK]');
    envTag.textContent = roleInfo.label;
    envDetail.textContent = `空间邻居数：${nbrEdges.length} 个（平均距离 ${avgDist} Å）。${roleInfo.explain}`;

    // Top 5 AA probability bars
    const probs = getProbsForRole(node.role, temperature).slice(0, 5);
    probList.innerHTML = probs.map(item => {
      const info = AA_INFO[item.aa];
      const pct = (item.prob * 100).toFixed(1);
      const barColor = getCSSVar(info.colorVar);
      return `
        <div class="prob-row">
          <span class="mono" style="font-weight:700; color:${barColor}">${item.aa} <span style="font-weight:400; color:var(--text-muted); font-size:10px;">${info.desc.slice(0,2)}</span></span>
          <div class="prob-bar-bg">
            <div class="prob-bar-fill" style="width:${pct}%; background:${barColor};"></div>
          </div>
          <span class="mono" style="text-align:right; color:var(--text-muted);">${pct}%</span>
        </div>
      `;
    }).join('');

    // Sequence strip
    const decodedCount = decodedSeq.filter(Boolean).length;
    decodeProgress.textContent = `${decodedCount} / ${nodes.length}`;
    seqStrip.innerHTML = nodes.map((n, i) => {
      const aa = decodedSeq[i];
      const isSel = i === selectedIdx;
      let style = '';
      if (aa) {
        const c = getCSSVar(AA_INFO[aa].colorVar);
        style = `background:${c}22; border-color:${c}; color:${c};`;
      }
      return `
        <button class="aa-chip ${isSel ? 'selected' : ''}" data-idx="${i}" style="${style}" title="残基 #${i + 1}">
          <span>${aa || '?'}</span>
          <small>${i + 1}</small>
        </button>
      `;
    }).join('');

    seqStrip.querySelectorAll('.aa-chip').forEach(btn => {
      btn.addEventListener('click', () => {
        selectedIdx = Number(btn.dataset.idx);
        updateUI();
      });
    });

    // Design metrics
    if (decodedCount === 0) {
      metricCore.textContent = '--';
      metricConf.textContent = '--';
      metricDdg.textContent = '待解码';
    } else {
      let match = 0;
      let confSum = 0;
      for (let i = 0; i < nodes.length; i++) {
        const aa = decodedSeq[i];
        if (!aa) continue;
        confSum += decodedConf[i];
        const t = AA_INFO[aa].type;
        const r = nodes[i].role;
        if (
          (r === 'core' && t === 'hydrophobic') ||
          (r === 'surface' && (t === 'positive' || t === 'negative' || t === 'polar')) ||
          (r === 'turn' && (t === 'special' || t === 'polar' || t === 'negative')) ||
          (r === 'pocket_neg' && (t === 'negative' || t === 'polar')) ||
          (r === 'pocket_hydro' && t === 'hydrophobic')
        ) {
          match++;
        }
      }
      const matchPct = Math.round((match / decodedCount) * 100);
      const avgConf = Math.round((confSum / decodedCount) * 100);
      metricCore.textContent = `${matchPct}%`;
      metricConf.textContent = `${avgConf}%`;
      metricDdg.textContent = matchPct >= 80 ? '极佳 (低能)' : (matchPct >= 60 ? '良好' : '高多样性');
    }
  }

  // 3D Projection helper
  function project(p, width, height) {
    const cosY = Math.cos(rotY), sinY = Math.sin(rotY);
    const cosX = Math.cos(rotX), sinX = Math.sin(rotX);

    // Rotate around Y
    const x1 = p.x * cosY - p.z * sinY;
    const z1 = p.x * sinY + p.z * cosY;
    // Rotate around X
    const y2 = p.y * cosX - z1 * sinX;
    const z2 = p.y * sinX + z1 * cosX;

    const fov = 360;
    const dist = 9.2;
    const scale = fov / (dist - z2);
    return {
      x: width / 2 + x1 * scale,
      y: height / 2 + y2 * scale,
      z: z2,
      scale
    };
  }

  function resizeCanvas() {
    const rect = canvas.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    canvas.width = Math.round(rect.width * dpr);
    canvas.height = Math.round(rect.height * dpr);
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  }

  function render3D() {
    const rect = canvas.getBoundingClientRect();
    const w = rect.width;
    const h = rect.height;
    ctx.clearRect(0, 0, w, h);

    if (!isDragging) {
      rotY += 0.0042;
    }
    animTime += 0.028;

    const primary = getCSSVar('--primary');
    const accent = getCSSVar('--accent');
    const textMuted = getCSSVar('--text-muted');
    const textMain = getCSSVar('--text');
    const bgElev = getCSSVar('--bg-elevated');

    projectedNodes = nodes.map((n, i) => ({
      ...project(n, w, h),
      idx: i,
      node: n
    }));

    // 1. Draw spatial k-NN edges
    for (const edge of edges) {
      const pu = projectedNodes[edge.u];
      const pv = projectedNodes[edge.v];
      const isSelectedEdge = (edge.u === selectedIdx || edge.v === selectedIdx);

      ctx.beginPath();
      ctx.moveTo(pu.x, pu.y);
      ctx.lineTo(pv.x, pv.y);
      if (stage === 1) {
        ctx.strokeStyle = isSelectedEdge ? primary : `${accent}66`;
        ctx.lineWidth = isSelectedEdge ? 2.4 : 1.4;
      } else if (stage === 2 && isSelectedEdge) {
        ctx.strokeStyle = primary;
        ctx.lineWidth = 2.2;
      } else {
        ctx.strokeStyle = isSelectedEdge ? `${primary}aa` : `${textMuted}38`;
        ctx.lineWidth = isSelectedEdge ? 1.8 : 1.0;
      }
      ctx.setLineDash([4, 4]);
      ctx.stroke();
      ctx.setLineDash([]);

      // Stage 1: Edge Update animation (pulses from both endpoints -> midpoint)
      if (stage === 1 && isSelectedEdge) {
        const t = (animTime % 1);
        const mx = (pu.x + pv.x) / 2;
        const my = (pu.y + pv.y) / 2;
        const p1x = pu.x + (mx - pu.x) * t;
        const p1y = pu.y + (my - pu.y) * t;
        const p2x = pv.x + (mx - pv.x) * t;
        const p2y = pv.y + (my - pv.y) * t;

        [ [p1x, p1y], [p2x, p2y] ].forEach(([px, py]) => {
          ctx.beginPath();
          ctx.arc(px, py, 3.6, 0, Math.PI * 2);
          ctx.fillStyle = primary;
          ctx.fill();
        });

        // Glowing midpoint edge state
        ctx.beginPath();
        ctx.arc(mx, my, 4.5 + Math.sin(animTime * 4) * 1.2, 0, Math.PI * 2);
        ctx.fillStyle = accent;
        ctx.fill();
      }

      // Stage 2: Node Update animation (pulses from neighbors -> selected residue)
      if (stage === 2 && isSelectedEdge) {
        const src = edge.u === selectedIdx ? pv : pu;
        const dst = edge.u === selectedIdx ? pu : pv;
        const t = (animTime % 1);
        const px = src.x + (dst.x - src.x) * t;
        const py = src.y + (dst.y - src.y) * t;
        ctx.beginPath();
        ctx.arc(px, py, 4.2, 0, Math.PI * 2);
        ctx.fillStyle = primary;
        ctx.fill();
      }
    }

    // 2. Draw peptide backbone trace (solid line connecting sequential residues)
    ctx.beginPath();
    projectedNodes.forEach((p, i) => {
      if (i === 0) ctx.moveTo(p.x, p.y);
      else ctx.lineTo(p.x, p.y);
    });
    ctx.strokeStyle = `${textMuted}88`;
    ctx.lineWidth = 3.2;
    ctx.lineJoin = 'round';
    ctx.stroke();

    // 3. Collect drawables (nodes + optional ligand) and depth-sort
    const drawList = projectedNodes.map(p => ({ kind: 'node', ...p }));
    if (ligand) {
      const pl = project(ligand, w, h);
      drawList.push({ kind: 'ligand', ...pl });
    }
    drawList.sort((a, b) => a.z - b.z);

    for (const item of drawList) {
      if (item.kind === 'ligand') {
        const r = 18 * (item.scale / 45);
        // Cross-interface dashed lines to pocket residues
        projectedNodes.forEach(p => {
          if (p.node.role === 'pocket_neg' || p.node.role === 'pocket_hydro') {
            ctx.beginPath();
            ctx.moveTo(item.x, item.y);
            ctx.lineTo(p.x, p.y);
            ctx.strokeStyle = `${accent}66`;
            ctx.lineWidth = 1.4;
            ctx.setLineDash([3, 3]);
            ctx.stroke();
            ctx.setLineDash([]);
          }
        });
        ctx.beginPath();
        ctx.arc(item.x, item.y, r, 0, Math.PI * 2);
        ctx.fillStyle = `${accent}cc`;
        ctx.fill();
        ctx.strokeStyle = '#fff';
        ctx.lineWidth = 2;
        ctx.stroke();
        ctx.fillStyle = '#fff';
        ctx.font = '700 11px sans-serif';
        ctx.textAlign = 'center';
        ctx.textBaseline = 'middle';
        ctx.fillText('配体+', item.x, item.y);
        continue;
      }

      const i = item.idx;
      const isSel = i === selectedIdx;
      const aa = decodedSeq[i];
      const radius = (isSel ? 15.5 : 12.2) * (item.scale / 42);

      // Node fill color depends on stage
      let fill = bgElev;
      if (aa) {
        fill = getCSSVar(AA_INFO[aa].colorVar);
      } else if (stage === 2) {
        // Highlight learned microenvironment role
        const role = item.node.role;
        if (role === 'core' || role === 'pocket_hydro') fill = getCSSVar('--hydrophobic');
        else if (role === 'turn') fill = getCSSVar('--special');
        else if (role === 'pocket_neg') fill = getCSSVar('--negative');
        else fill = getCSSVar('--positive');
      } else if (isSel) {
        fill = primary;
      } else {
        fill = getCSSVar('--bg-subtle');
      }

      // Outer pulse ring on selected residue
      if (isSel) {
        ctx.beginPath();
        ctx.arc(item.x, item.y, radius + 4 + Math.sin(animTime * 4) * 2.5, 0, Math.PI * 2);
        ctx.strokeStyle = `${primary}aa`;
        ctx.lineWidth = 2;
        ctx.stroke();
      }

      ctx.beginPath();
      ctx.arc(item.x, item.y, radius, 0, Math.PI * 2);
      ctx.fillStyle = fill;
      ctx.fill();
      ctx.strokeStyle = isSel ? '#ffffff' : `${textMain}55`;
      ctx.lineWidth = isSel ? 2.4 : 1.4;
      ctx.stroke();

      // Label inside sphere
      ctx.fillStyle = (aa || stage === 2 || isSel) ? '#ffffff' : textMain;
      ctx.font = `700 ${Math.max(10, Math.round(radius * 0.85))}px monospace`;
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
      ctx.fillText(aa ? aa : `${i + 1}`, item.x, item.y + 0.5);
    }

    requestAnimationFrame(render3D);
  }

  // Mouse interactions on Canvas
  let moved = false;
  canvas.addEventListener('pointerdown', e => {
    isDragging = true;
    moved = false;
    lastMouse = { x: e.clientX, y: e.clientY };
    canvas.setPointerCapture(e.pointerId);
  });

  canvas.addEventListener('pointermove', e => {
    if (!isDragging) return;
    const dx = e.clientX - lastMouse.x;
    const dy = e.clientY - lastMouse.y;
    if (Math.hypot(dx, dy) > 3) moved = true;
    rotY += dx * 0.008;
    rotX = Math.max(-1.2, Math.min(1.2, rotX + dy * 0.008));
    lastMouse = { x: e.clientX, y: e.clientY };
  });

  canvas.addEventListener('pointerup', e => {
    isDragging = false;
    if (!moved) {
      const rect = canvas.getBoundingClientRect();
      const mx = e.clientX - rect.left;
      const my = e.clientY - rect.top;
      let best = -1;
      let bestD = 24;
      for (const p of projectedNodes) {
        const d = Math.hypot(p.x - mx, p.y - my);
        if (d < bestD) {
          bestD = d;
          best = p.idx;
        }
      }
      if (best !== -1) {
        selectedIdx = best;
        updateUI();
      }
    }
  });

  // Wire controls
  document.querySelectorAll('.motif-btn').forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('.motif-btn').forEach(b => b.classList.remove('btn-active'));
      btn.classList.add('btn-active');
      resetMotif(btn.dataset.motif);
    });
  });

  document.querySelectorAll('.stage-btn').forEach(btn => {
    btn.addEventListener('click', () => {
      setStage(Number(btn.dataset.stage), true);
    });
  });

  knnSlider.addEventListener('input', e => {
    knnK = Number(e.target.value);
    knnVal.textContent = knnK;
    buildKNNGraph();
    updateUI();
  });

  tempSlider.addEventListener('input', e => {
    temperature = Number(e.target.value);
    tempVal.textContent = temperature.toFixed(1);
    if (stage === 3) {
      startDecoding(false);
    } else {
      updateUI();
    }
  });

  document.getElementById('btn-run-all').addEventListener('click', () => {
    clearTimers();
    setStage(0);
    autoPlayTimers.push(setTimeout(() => setStage(1), 1600));
    autoPlayTimers.push(setTimeout(() => setStage(2), 3400));
    autoPlayTimers.push(setTimeout(() => setStage(3, true), 5200));
  });

  document.getElementById('btn-resample').addEventListener('click', () => {
    setStage(3, true);
  });

  themeToggle.addEventListener('click', () => {
    const isLight = document.body.classList.toggle('light-theme');
    themeToggle.textContent = isLight ? '🌙 深色' : '☀️ 浅色';
    updateUI();
  });

  window.addEventListener('resize', resizeCanvas);

  // Initialize
  resizeCanvas();
  resetMotif('helix');
  requestAnimationFrame(render3D);
})();
