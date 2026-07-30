import React, { useState, useEffect, useRef, useMemo } from 'react';
import Plot from 'react-plotly.js';
import CytoscapeComponent from 'react-cytoscapejs';
import umapDataJson from './umap_data.json';  // <- Import the JSON file
import nodeExpression from './node_expression.json';  // per-dataset { gene: mean_expression }

const heatmapContext = require.context('./coexpression_outputs', false, /^\.\/heatmap_.*\.json$/);
const cytoscapeContext = require.context('./coexpression_outputs', false, /^\.\/cytoscape_.*\.json$/);

function buildCoexpressionDatasets() {
  const datasets = {};

  heatmapContext.keys().forEach((path) => {
    const key = path.replace('./heatmap_', '').replace('.json', '');
    datasets[key] = {
      ...(datasets[key] || {}),
      key,
      heatmap: heatmapContext(path),
    };
  });

  cytoscapeContext.keys().forEach((path) => {
    const key = path.replace('./cytoscape_', '').replace('.json', '');
    datasets[key] = {
      ...(datasets[key] || {}),
      key,
      cytoscape: cytoscapeContext(path),
    };
  });

  return Object.values(datasets)
    .filter((dataset) => dataset.heatmap && dataset.cytoscape)
    .sort((a, b) => {
      const aLeiden = a.key.match(/^leiden_(\d+)$/);
      const bLeiden = b.key.match(/^leiden_(\d+)$/);
      if (a.key === 'all_slcs') return -1;
      if (b.key === 'all_slcs') return 1;
      if (aLeiden && bLeiden) return Number(aLeiden[1]) - Number(bLeiden[1]);
      if (aLeiden) return 1;
      if (bLeiden) return -1;
      return a.key.localeCompare(b.key);
    });
}

const coexpressionDatasets = buildCoexpressionDatasets();

function formatCoexpressionTitle(key) {
  if (key === 'all_slcs') return 'All SLCs';
  if (key.startsWith('leiden_')) return `Leiden ${key.replace('leiden_', '')}`;
  return key.replace(/_/g, ' ');
}

function heatmapTrace({ x, y, z }) {
  return {
    x,
    y,
    z,
    type: 'heatmap',
    colorscale: 'RdBu',
    reversescale: false,
    zmin: -1,
    zmid: 0,
    zmax: 1,
    hovertemplate: '%{y} vs %{x}<br>corr: %{z:.3f}<extra></extra>',
    colorbar: { title: 'Spearman r', tickfont: { color: '#fff' }, titlefont: { color: '#fff' } },
  };
}

function CoexpressionHeatmap({ heatmap, title }) {
  const [selection, setSelection] = useState(null);

  const handleSelected = (event) => {
    // Plotly fires onSelected with undefined when the user clears a selection
    // (double-click, click outside the box). Ignore those.
    if (!event || !event.range) return;
    const xRange = event.range.x;
    const yRange = event.range.y;
    if (!xRange || !yRange) return;

    const nx = heatmap.x.length;
    const ny = heatmap.y.length;
    // For category axes, range values come back as fractional positional
    // indices (e.g. 12.4 to 38.7). Round outward to fully include any cell
    // the user dragged the box across.
    const xLo = Math.max(0, Math.floor(Math.min(xRange[0], xRange[1])));
    const xHi = Math.min(nx - 1, Math.ceil(Math.max(xRange[0], xRange[1])));
    const yLo = Math.max(0, Math.floor(Math.min(yRange[0], yRange[1])));
    const yHi = Math.min(ny - 1, Math.ceil(Math.max(yRange[0], yRange[1])));
    if (xHi < xLo || yHi < yLo) return;

    setSelection({
      x: heatmap.x.slice(xLo, xHi + 1),
      y: heatmap.y.slice(yLo, yHi + 1),
      z: heatmap.z.slice(yLo, yHi + 1).map((row) => row.slice(xLo, xHi + 1)),
      sourceTitle: title,
    });
  };

  return (
    <>
      <Plot
        data={[heatmapTrace(heatmap)]}
        layout={{
          title: {
            text: `${title} — drag a box to inspect a labeled region`,
            font: { color: '#fff' },
          },
          width: 900,
          height: 900,
          paper_bgcolor: '#1e293b',
          plot_bgcolor: '#1e293b',
          font: { color: '#fff' },
          dragmode: 'select',
          selectdirection: 'any',
          xaxis: {
            type: 'category',
            showticklabels: false,
            ticks: '',
            scaleanchor: 'y',
            automargin: true,
          },
          yaxis: {
            type: 'category',
            showticklabels: false,
            ticks: '',
            autorange: 'reversed',
            automargin: true,
          },
          margin: { l: 40, r: 40, t: 60, b: 40 },
        }}
        config={{ responsive: true, displaylogo: false }}
        onSelected={handleSelected}
      />
      {selection && (
        <CoexpressionHeatmapDetail
          selection={selection}
          onClose={() => setSelection(null)}
        />
      )}
    </>
  );
}

function CoexpressionHeatmapDetail({ selection, onClose }) {
  const nx = selection.x.length;
  const ny = selection.y.length;
  const maxDim = Math.max(nx, ny);
  const tickFontSize = maxDim > 80 ? 8 : maxDim > 40 ? 10 : 12;
  const pxPerLabel = maxDim > 80 ? 14 : maxDim > 40 ? 18 : 22;
  const width = Math.max(700, Math.min(1800, nx * pxPerLabel + 220));
  const height = Math.max(700, Math.min(1800, ny * pxPerLabel + 220));

  return (
    <div
      onClick={onClose}
      style={{
        position: 'fixed',
        inset: 0,
        background: 'rgba(0, 0, 0, 0.7)',
        display: 'flex',
        alignItems: 'center',
        justifyContent: 'center',
        zIndex: 2000,
      }}
    >
      <div
        onClick={(e) => e.stopPropagation()}
        style={{
          position: 'relative',
          background: '#1e293b',
          padding: 20,
          borderRadius: 8,
          maxWidth: '95vw',
          maxHeight: '95vh',
          overflow: 'auto',
          boxShadow: '0 8px 24px rgba(0, 0, 0, 0.5)',
        }}
      >
        <button
          onClick={onClose}
          style={{
            position: 'absolute',
            top: 12,
            right: 12,
            background: '#475569',
            color: '#fff',
            border: 'none',
            borderRadius: 4,
            padding: '6px 14px',
            cursor: 'pointer',
            fontSize: 14,
            zIndex: 1,
          }}
        >
          Close
        </button>
        <Plot
          data={[heatmapTrace(selection)]}
          layout={{
            title: {
              text: `${selection.sourceTitle} — ${nx} × ${ny} subset`,
              font: { color: '#fff' },
            },
            width,
            height,
            paper_bgcolor: '#1e293b',
            plot_bgcolor: '#1e293b',
            font: { color: '#fff' },
            xaxis: {
              type: 'category',
              tickmode: 'array',
              tickvals: selection.x,
              ticktext: selection.x,
              tickangle: -90,
              tickfont: { size: tickFontSize, color: '#fff' },
              automargin: true,
              scaleanchor: 'y',
            },
            yaxis: {
              type: 'category',
              tickmode: 'array',
              tickvals: selection.y,
              ticktext: selection.y,
              tickfont: { size: tickFontSize, color: '#fff' },
              automargin: true,
              autorange: 'reversed',
            },
            margin: { l: 100, r: 40, t: 60, b: 100 },
          }}
          config={{ responsive: true, displaylogo: false }}
        />
      </div>
    </div>
  );
}

// Cytoscape's cose layout uses Math.random() for initial positions and has no
// seed option. A fixed-seed PRNG alone is NOT enough to make layouts
// reproducible: cose's randomizePositions() consumes the random stream in
// cy.nodes() *iteration order*, and that order is not stable across dataset
// switches (shared gene nodes like EPCAM/SLC* persist in the cy instance and
// new nodes append), so the same seed maps to different nodes each visit.
//
// Instead we derive each node's starting position deterministically from its
// *id* (order-independent) and run cose with randomize:false. The Math.random
// swap below is kept as a belt-and-suspenders guard for cose's only other
// random draw (randomDistance, used to nudge exactly-coincident nodes apart),
// which our distinct id-keyed starts should prevent from ever triggering.
const LAYOUT_SEED = 42;
function makeSeededRandom(seed) {
  let state = seed >>> 0;
  return () => {
    state = (state + 0x6D2B79F5) | 0;
    let t = Math.imul(state ^ (state >>> 15), 1 | state);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

// FNV-1a hash of a string -> float in [0, 1). Stable across reloads and
// independent of any collection/iteration order.
function hashStringToUnit(str) {
  let h = 0x811c9dc5;
  for (let i = 0; i < str.length; i += 1) {
    h ^= str.charCodeAt(i);
    h = Math.imul(h, 0x01000193);
  }
  return (h >>> 0) / 4294967296;
}

// Deterministic starting position for a node, a pure function of its id. Using
// separate salted hashes for x/y decorrelates the two axes.
function seededPositionForId(id, width, height) {
  return {
    x: hashStringToUnit(`${id}#x`) * width,
    y: hashStringToUnit(`${id}#y`) * height,
  };
}

// Node bubble sizing by expression. Nodes map their mean expression onto a
// diameter in [MIN_NODE_SIZE, MAX_NODE_SIZE] — more expression, bigger bubble.
const MIN_NODE_SIZE = 20;
const MAX_NODE_SIZE = 85;

// Expression range over every dataset/gene. Used by the "global" sizing mode so
// node diameters are comparable across networks (a big node in one cell type is
// the same expression as a big node in another).
const GLOBAL_EXPR_RANGE = (() => {
  let lo = Infinity;
  let hi = -Infinity;
  for (const dataset of Object.values(nodeExpression)) {
    for (const value of Object.values(dataset)) {
      if (value < lo) lo = value;
      if (value > hi) hi = value;
    }
  }
  return { lo, hi };
})();

function CoexpressionNetwork({
  cyto,
  title,
  expression = {},
  normMode = 'network',
  width = 900,
  height = 700,
}) {
  const [tooltip, setTooltip] = useState(null);
  const cyRef = useRef(null);
  // Pinned focal node id (sticky highlight). Ref so the cytoscape event
  // handlers — which are attached once per cy instance — can read the latest
  // value without re-binding on every render.
  const pinnedNodeIdRef = useRef(null);

  const layoutConfig = useMemo(
    () => ({
      name: 'cose',
      animate: false,
      fit: true,
      padding: 30,
      // Starting positions are seeded deterministically from node ids just
      // before each run (see the relayout effect), so let cose keep them
      // rather than re-randomizing in (unstable) iteration order.
      randomize: false,
      idealEdgeLength: 140,
      nodeRepulsion: 20000,
      componentSpacing: 140,
      nodeOverlap: 30,
      avoidOverlap: true,
      avoidOverlapPadding: 18,
    }),
    []
  );

  // No-op layout handed to CytoscapeComponent so react-cytoscapejs doesn't run
  // an (unseeded) cose pass on mount before our seeded relayout effect does.
  // Stable identity keeps it from re-running on element updates.
  const presetLayout = useMemo(() => ({ name: 'preset' }), []);

  // react-cytoscapejs replaces elements via cy.json() when `elements` changes,
  // but doesn't reliably re-run the layout config — new nodes from a switched
  // dataset land at (0,0). Force a re-layout whenever cyto changes; the
  // layoutstop handler attached in handleCy then runs the overlap post-pass.
  useEffect(() => {
    const cy = cyRef.current;
    if (!cy) return;
    // Switching datasets — drop any pin from the previous network so a stale
    // node id doesn't accidentally match in the new graph.
    pinnedNodeIdRef.current = null;
    setTooltip(null);
    // Seed every node's starting position from its id (order-independent) so
    // cose (randomize:false) produces the same layout for a given network on
    // every visit, regardless of what was viewed before.
    cy.batch(() => {
      cy.nodes().forEach((n) => {
        n.position(seededPositionForId(n.id(), width, height));
      });
    });
    cy.layout(layoutConfig).run();
  }, [cyto, layoutConfig, width, height]);

  // Adjacency: nodeId -> [{other, weight, pval?}, ...] sorted by |weight| desc
  const nodeConnections = useMemo(() => {
    const map = {};
    for (const edge of cyto.edges) {
      const { source, target, weight, pval } = edge.data;
      (map[source] = map[source] || []).push({ other: target, weight, pval });
      (map[target] = map[target] || []).push({ other: source, weight, pval });
    }
    for (const k in map) map[k].sort((a, b) => Math.abs(b.weight) - Math.abs(a.weight));
    return map;
  }, [cyto]);

  // Expression range that drives node sizing. "network" scales to just the
  // genes in this graph (best for reading structure within one cell type);
  // "global" uses the range across all datasets (comparable across networks).
  const nodeSizeRange = useMemo(() => {
    if (normMode === 'global') return GLOBAL_EXPR_RANGE;
    let lo = Infinity;
    let hi = -Infinity;
    for (const node of cyto.nodes) {
      const value = expression[node.data.id];
      if (value == null) continue;
      if (value < lo) lo = value;
      if (value > hi) hi = value;
    }
    if (!Number.isFinite(lo)) return { lo: 0, hi: 1 };
    return { lo, hi };
  }, [cyto, expression, normMode]);

  // Stamp each node with its expression so the stylesheet's mapData(expr, ...)
  // can size it. Genes with no expression value fall back to the low end.
  // Edges carry a significance flag (q_pool_z < 0.05 & co_detected >= 10) added
  // by add_significance_flag.py; the ones explicitly False get the
  // `.insignificant` class so the stylesheet can dash/fade them. Datasets with
  // no null run (leiden_*, all_slcs) have no flag -> left styled as normal.
  const elements = useMemo(
    () => [
      ...cyto.nodes.map((node) => ({
        ...node,
        data: { ...node.data, expr: expression[node.data.id] ?? 0 },
      })),
      ...cyto.edges.map((edge) =>
        edge.data.significant === false ? { ...edge, classes: 'insignificant' } : edge
      ),
    ],
    [cyto, expression]
  );

  // Diameter as a function of node expression. When every node shares one value
  // (degenerate range, e.g. a tiny cluster) mapData would divide by zero, so
  // fall back to a fixed mid-size.
  const { lo: exprLo, hi: exprHi } = nodeSizeRange;
  const nodeSize =
    exprHi > exprLo
      ? `mapData(expr, ${exprLo}, ${exprHi}, ${MIN_NODE_SIZE}, ${MAX_NODE_SIZE})`
      : (MIN_NODE_SIZE + MAX_NODE_SIZE) / 2;

  const stylesheet = [
    {
      selector: 'node',
      style: {
        'shape': 'ellipse',
        'background-color': '#38bdf8',
        'label': 'data(id)',
        'color': '#fff',
        'font-size': 11,
        'font-weight': 500,
        'text-valign': 'center',
        'text-halign': 'center',
        // Diameter encodes expression (see nodeSize). Labels stay centered and
        // can overflow small bubbles; a dark text outline keeps them readable
        // over edges and neighbouring nodes.
        'width': nodeSize,
        'height': nodeSize,
        'text-outline-width': 2,
        'text-outline-color': '#1e293b',
        'border-width': 1,
        'border-color': '#0ea5e9',
      },
    },
    {
      selector: 'edge',
      style: {
        'width': 'mapData(abs_weight, 0, 1, 1, 6)',
        // positive correlation -> red, negative -> blue
        'line-color': (ele) => (ele.data('weight') >= 0 ? '#ef4444' : '#3b82f6'),
        'opacity': 0.7,
        'curve-style': 'straight',
      },
    },
    // Not significant (q_pool_z >= 0.05 or fewer than 10 co-detecting cells):
    // dashed and dimmed. Placed before .connected so a highlighted edge regains
    // full opacity on hover while keeping the dashed line as the signal.
    {
      selector: 'edge.insignificant',
      style: {
        'line-style': 'dashed',
        'opacity': 0.25,
      },
    },
    {
      selector: 'node:selected',
      style: {
        'background-color': '#fbbf24',
        'border-color': '#f59e0b',
        'border-width': 2,
      },
    },
    // Neighborhood-highlight states, applied/cleared by the mouseover handler.
    {
      selector: '.faded',
      style: {
        'opacity': 0.15,
        'text-opacity': 0.15,
      },
    },
    {
      selector: 'node.connected',
      style: {
        'background-color': '#a78bfa',
        'border-color': '#7c3aed',
        'border-width': 2,
      },
    },
    {
      selector: 'edge.connected',
      style: {
        'opacity': 1,
        'width': 'mapData(abs_weight, 0, 1, 2, 7)',
        'line-color': (ele) => (ele.data('weight') >= 0 ? '#dc2626' : '#1d4ed8'),
      },
    },
    {
      selector: 'node.focal',
      style: {
        'background-color': '#fbbf24',
        'border-color': '#f59e0b',
        'border-width': 3,
      },
    },
  ];

  const separateOverlappingNodes = (cy, minDistance = 80, maxIterations = 250) => {
    // Iterate in a stable id-sorted order so the push sequence (and thus the
    // final nudged positions) doesn't depend on cy.nodes() insertion order,
    // which varies as datasets are switched.
    const nodes = cy.nodes().sort((a, b) => {
      const ai = a.id();
      const bi = b.id();
      // eslint-disable-next-line no-nested-ternary
      return ai < bi ? -1 : ai > bi ? 1 : 0;
    });
    if (nodes.length < 2) return;

    for (let iteration = 0; iteration < maxIterations; iteration += 1) {
      let moved = false;

      for (let i = 0; i < nodes.length; i += 1) {
        const a = nodes[i];

        for (let j = i + 1; j < nodes.length; j += 1) {
          const b = nodes[j];
          // Read both positions fresh: earlier pushes inside this j-loop have
          // already moved `a`, so a captured-once aPos goes stale and the next
          // push overwrites it back near the original spot.
          const aPos = a.position();
          const bPos = b.position();
          let dx = bPos.x - aPos.x;
          let dy = bPos.y - aPos.y;
          let distance = Math.sqrt(dx * dx + dy * dy);

          if (distance >= minDistance) continue;

          if (distance === 0) {
            const angle = ((i + 1) * (j + 1) * 137.508 * Math.PI) / 180;
            dx = Math.cos(angle);
            dy = Math.sin(angle);
            distance = 1;
          }

          const push = (minDistance - distance) / 2;
          const ux = dx / distance;
          const uy = dy / distance;

          a.position({
            x: aPos.x - ux * push,
            y: aPos.y - uy * push,
          });
          b.position({
            x: bPos.x + ux * push,
            y: bPos.y + uy * push,
          });
          moved = true;
        }
      }

      if (!moved) break;
    }

    cy.fit(undefined, 30);
  };

  const handleCy = (cy) => {
    cyRef.current = cy;
    if (!cy.scratch('_layoutHandlersAttached')) {
      cy.scratch('_layoutHandlersAttached', true);

      // Seed Math.random for the duration of every layout run so cose's
      // initial randomization is reproducible. Restore on layoutstop, after
      // the overlap post-pass (which is deterministic but kept inside the
      // seeded window in case future tweaks introduce randomness).
      let savedRandom = null;
      cy.on('layoutstart', () => {
        if (savedRandom !== null) return;
        savedRandom = Math.random;
        Math.random = makeSeededRandom(LAYOUT_SEED);
      });
      cy.on('layoutstop', () => separateOverlappingNodes(cy));
      cy.on('layoutstop', () => {
        if (savedRandom !== null) {
          Math.random = savedRandom;
          savedRandom = null;
        }
      });
    }

    const applyHighlight = (node) => {
      cy.batch(() => {
        cy.elements().addClass('faded');
        node.neighborhood().removeClass('faded').addClass('connected');
        node.removeClass('faded').addClass('focal');
      });
    };
    const clearHighlight = () => {
      cy.batch(() => {
        cy.elements().removeClass('faded connected focal');
      });
    };

    cy.on('mouseover', 'node', (evt) => {
      const node = evt.target;
      const id = node.data('id');
      const p = evt.renderedPosition || node.renderedPosition();
      setTooltip({ type: 'node', id, conns: nodeConnections[id] || [], x: p.x, y: p.y });

      // While a node is pinned, hover doesn't move the highlight — only the
      // tooltip follows the cursor so you can still read other nodes.
      if (pinnedNodeIdRef.current !== null) return;
      applyHighlight(node);
    });
    cy.on('mouseout', 'node', () => {
      setTooltip(null);
      if (pinnedNodeIdRef.current !== null) return;
      clearHighlight();
    });

    // Click a node to pin its highlight; click the same node again, click a
    // different node, or click empty canvas to release.
    cy.on('tap', 'node', (evt) => {
      const node = evt.target;
      const id = node.data('id');
      if (pinnedNodeIdRef.current === id) {
        pinnedNodeIdRef.current = null;
        clearHighlight();
        setTooltip(null);
        return;
      }
      pinnedNodeIdRef.current = id;
      applyHighlight(node);
      const p = evt.renderedPosition || node.renderedPosition();
      setTooltip({ type: 'node', id, conns: nodeConnections[id] || [], x: p.x, y: p.y });
    });
    cy.on('tap', (evt) => {
      // Background tap: target === cy when no element was hit.
      if (evt.target !== cy) return;
      if (pinnedNodeIdRef.current === null) return;
      pinnedNodeIdRef.current = null;
      clearHighlight();
      setTooltip(null);
    });
    cy.on('mouseover', 'edge', (evt) => {
      const d = evt.target.data();
      const p = evt.renderedPosition;
      setTooltip({
        type: 'edge',
        source: d.source,
        target: d.target,
        weight: d.weight,
        pval: d.pval,
        significant: d.significant,
        q_pool_z: d.q_pool_z,
        co_detected: d.co_detected,
        x: p.x,
        y: p.y,
      });
    });
    cy.on('mouseout', 'edge', () => setTooltip(null));
  };

  // Significance is only present for cell-type datasets (see elements comment).
  const hasSignificance = cyto.edges.some((e) => e.data.significant !== undefined);
  const sigCount = cyto.edges.filter((e) => e.data.significant === true).length;

  return (
    <div>
      {title && (
        <div style={{ color: '#fff', fontSize: 16, marginBottom: 4, textAlign: 'center' }}>
          {title} — {cyto.nodes.length} nodes, {cyto.edges.length} edges
        </div>
      )}
      {hasSignificance && (
        <div style={{ color: '#94a3b8', fontSize: 12, marginBottom: 10, textAlign: 'center' }}>
          <span style={{ color: '#e2e8f0' }}>─── solid</span> significant ({sigCount})
          {'   '}
          <span style={{ color: '#e2e8f0' }}>- - - dashed</span> not significant (
          {cyto.edges.length - sigCount}) · q&nbsp;&lt;&nbsp;0.05 &amp; ≥10 co-detected
        </div>
      )}
      <div style={{ position: 'relative', width, height }}>
        <CytoscapeComponent
          elements={elements}
          stylesheet={stylesheet}
          layout={presetLayout}
          style={{ width, height, background: '#1e293b', borderRadius: 8 }}
          minZoom={0.2}
          maxZoom={3}
          cy={handleCy}
        />
        {tooltip && (
          <div
            style={{
              position: 'absolute',
              left: Math.min(tooltip.x + 12, width - 270),
              top: Math.min(tooltip.y + 12, height - 20),
              maxWidth: 260,
              maxHeight: 300,
              overflowY: 'auto',
              padding: '8px 12px',
              background: 'rgba(15, 23, 42, 0.95)',
              color: '#fff',
              border: '1px solid #475569',
              borderRadius: 6,
              fontSize: 12,
              pointerEvents: 'none',
              zIndex: 1000,
            }}
          >
            {tooltip.type === 'edge' ? (
              <div>
                <div style={{ fontWeight: 600, marginBottom: 4 }}>
                  {tooltip.source} ↔ {tooltip.target}
                </div>
                <div>
                  weight:{' '}
                  <span style={{ color: tooltip.weight >= 0 ? '#ef4444' : '#3b82f6' }}>
                    {tooltip.weight.toFixed(3)}
                  </span>
                </div>
                {tooltip.pval !== undefined && (
                  <div>pval: {Number(tooltip.pval).toExponential(2)}</div>
                )}
                {tooltip.q_pool_z != null && (
                  <div>q (pooled z): {Number(tooltip.q_pool_z).toExponential(2)}</div>
                )}
                {tooltip.co_detected != null && (
                  <div>co-detected: {tooltip.co_detected} cells</div>
                )}
                {tooltip.significant !== undefined && (
                  <div
                    style={{
                      marginTop: 4,
                      fontWeight: 600,
                      color: tooltip.significant ? '#4ade80' : '#f59e0b',
                    }}
                  >
                    {tooltip.significant
                      ? '✓ significant'
                      : tooltip.co_detected != null && tooltip.co_detected < 10
                        ? '✗ not significant (co-detected < 10)'
                        : '✗ not significant'}
                  </div>
                )}
              </div>
            ) : (
              <div>
                <div style={{ fontWeight: 600, marginBottom: 2 }}>{tooltip.id}</div>
                <div style={{ color: '#cbd5e1', marginBottom: 6 }}>
                  expression:{' '}
                  <span style={{ color: '#fff', fontWeight: 600 }}>
                    {expression[tooltip.id] != null ? expression[tooltip.id].toFixed(2) : '–'}
                  </span>
                  {' · '}
                  {tooltip.conns.length} connections
                </div>
                {tooltip.conns.length > 0 && (
                  <div
                    style={{
                      display: 'flex',
                      gap: 8,
                      color: '#64748b',
                      fontSize: 11,
                      marginBottom: 2,
                    }}
                  >
                    <span style={{ flex: 1 }}>gene</span>
                    <span style={{ width: 34, textAlign: 'right' }}>expr</span>
                    <span style={{ width: 44, textAlign: 'right' }}>corr</span>
                  </div>
                )}
                {tooltip.conns.map((c, i) => (
                  <div key={i} style={{ display: 'flex', gap: 8 }}>
                    <span
                      style={{
                        flex: 1,
                        overflow: 'hidden',
                        textOverflow: 'ellipsis',
                        whiteSpace: 'nowrap',
                      }}
                    >
                      {c.other}
                    </span>
                    <span style={{ width: 34, textAlign: 'right', color: '#94a3b8' }}>
                      {expression[c.other] != null ? expression[c.other].toFixed(2) : '–'}
                    </span>
                    <span
                      style={{
                        width: 44,
                        textAlign: 'right',
                        color: c.weight >= 0 ? '#ef4444' : '#3b82f6',
                      }}
                    >
                      {c.weight.toFixed(3)}
                    </span>
                  </div>
                ))}
              </div>
            )}
          </div>
        )}
      </div>
    </div>
  );
}

function App() {
  const [umapData, setUmapData] = useState([]);
  const [hoveredPoint, setHoveredPoint] = useState(null);
  const [hoveredLabel, setHoveredLabel] = useState(null);
  const [selectedLabelType, setSelectedLabelType] = useState('leiden');
  const [selectedCoexpressionKey, setSelectedCoexpressionKey] = useState(
    coexpressionDatasets.find((dataset) => dataset.key === 'Mature_colonocyte')?.key
      || coexpressionDatasets[0]?.key
      || ''
  );
  // How network node bubbles are scaled by expression: 'network' (relative to
  // this graph) or 'global' (comparable across all networks).
  const [expressionNormMode, setExpressionNormMode] = useState('network');
  const canvasRef = useRef(null);

  // Reset legend hover when the user switches what we color by, otherwise a
  // stale label from the previous label space lingers and dims everything.
  useEffect(() => {
    setHoveredLabel(null);
  }, [selectedLabelType]);

  // Sorted legend entries for the current label type. Leiden ids are numeric;
  // everything else is sorted alphabetically.
  const legendItems = useMemo(() => {
    const colorMap = umapDataJson.colorMaps[selectedLabelType] || {};
    const entries = Object.entries(colorMap);
    if (selectedLabelType === 'leiden') {
      entries.sort((a, b) => Number(a[0]) - Number(b[0]));
    } else {
      entries.sort((a, b) => String(a[0]).localeCompare(String(b[0])));
    }
    return entries;
  }, [selectedLabelType]);
  const selectedCoexpression = coexpressionDatasets.find(
    (dataset) => dataset.key === selectedCoexpressionKey
  );

  useEffect(() => {
    const { data, labels } = umapDataJson;
    
    // Create points with all label information
    const points = data.map((coords, idx) => ({
      x: coords[0],
      y: coords[1],
      leiden: labels.leiden[idx],
      level_3_annot: labels.level_3_annot[idx],
      level_2_annot: labels.level_2_annot[idx],
      organ_unified: labels.organ_unified[idx],
      donorID_unified: labels.donorID_unified[idx],
      id: idx
    }));

    // Normalize coordinates to fit canvas
    const xValues = points.map(p => p.x);
    const yValues = points.map(p => p.y);
    // OR even better (most efficient for large arrays):
    let xMin = Infinity, xMax = -Infinity;
    let yMin = Infinity, yMax = -Infinity;
    for (let i = 0; i < xValues.length; i++) {
      if (xValues[i] < xMin) xMin = xValues[i];
      if (xValues[i] > xMax) xMax = xValues[i];
      if (yValues[i] < yMin) yMin = yValues[i];
      if (yValues[i] > yMax) yMax = yValues[i];
}

    const normalizedPoints = points.map(p => ({
      ...p,
      x: ((p.x - xMin) / (xMax - xMin)) * 0.9 + 0.05,
      y: 1-(((p.y - yMin) / (yMax - yMin)) * 0.9 + 0.05)
    }));

    setUmapData(normalizedPoints);
  }, []);

  useEffect(() => {
    if (!canvasRef.current || umapData.length === 0) return;

    const canvas = canvasRef.current;
    const ctx = canvas.getContext('2d');
    const width = canvas.width;
    const height = canvas.height;

    // Clear canvas
    ctx.fillStyle = '#0f172a';
    ctx.fillRect(0, 0, width, height);

    // Get the current color map
    const colorMap = umapDataJson.colorMaps[selectedLabelType];

    // Two-pass when a legend item is hovered: first draw the non-matching
    // cells dim and small as the background, then draw the matching cells on
    // top so they're not occluded.
    if (hoveredLabel !== null) {
      ctx.fillStyle = 'rgba(120, 120, 120, 0.18)';
      umapData.forEach((point) => {
        if (point[selectedLabelType] === hoveredLabel) return;
        const x = point.x * width;
        const y = point.y * height;
        ctx.beginPath();
        ctx.arc(x, y, 1.5, 0, 2 * Math.PI);
        ctx.fill();
      });
    }

    // Foreground pass: matching cells (or all cells when nothing is hovered).
    umapData.forEach((point, idx) => {
      if (hoveredLabel !== null && point[selectedLabelType] !== hoveredLabel) return;
      const x = point.x * width;
      const y = point.y * height;

      const label = point[selectedLabelType];
      ctx.fillStyle = colorMap[label] || '#888888';

      if (hoveredPoint === idx) {
        ctx.beginPath();
        ctx.arc(x, y, 5, 0, 2 * Math.PI);
        ctx.fillStyle = '#fbbf24';
        ctx.fill();
        ctx.strokeStyle = '#fff';
        ctx.lineWidth = 2;
        ctx.stroke();
      } else {
        ctx.beginPath();
        ctx.arc(x, y, hoveredLabel !== null ? 3 : 2, 0, 2 * Math.PI);
        ctx.fill();
        ctx.strokeStyle = 'rgba(255,255,255,0.2)';
        ctx.lineWidth = 1;
        ctx.stroke();
      }
    });
  }, [umapData, hoveredPoint, selectedLabelType, hoveredLabel]);

  const handleMouseMove = (e) => {
    const canvas = canvasRef.current;
    const rect = canvas.getBoundingClientRect();
    const mouseX = e.clientX - rect.left;
    const mouseY = e.clientY - rect.top;

    let nearestIdx = null;
    let minDist = Infinity;

    umapData.forEach((point, idx) => {
      const x = point.x * canvas.width;
      const y = point.y * canvas.height;
      const dist = Math.sqrt((x - mouseX) ** 2 + (y - mouseY) ** 2);
      
      if (dist < 15 && dist < minDist) {
        minDist = dist;
        nearestIdx = idx;
      }
    });

    setHoveredPoint(nearestIdx);
  };

  const handleMouseLeave = () => {
    setHoveredPoint(null);
  };

  // Get unique labels for the current label type
  const getUniqueLabelCounts = () => {
    const colorMap = umapDataJson.colorMaps[selectedLabelType];
    return Object.keys(colorMap).length;
  };

  return (
    <div style={{
      display: 'flex',
      flexDirection: 'column',
      alignItems: 'center',
      justifyContent: 'center',
      minHeight: '100vh',
      backgroundColor: '#0f172a',
      color: '#fff',
      fontFamily: 'system-ui, -apple-system, sans-serif'
    }}>
      {/* Controls */}
      <div style={{
        marginBottom: '20px',
        padding: '20px',
        backgroundColor: '#1e293b',
        borderRadius: '8px',
        boxShadow: '0 4px 6px rgba(0,0,0,0.3)'
      }}>
        <label style={{ marginRight: '10px', fontSize: '16px' }}>
          Color by:
        </label>
        <select 
          value={selectedLabelType}
          onChange={(e) => setSelectedLabelType(e.target.value)}
          style={{
            padding: '8px 12px',
            fontSize: '14px',
            borderRadius: '4px',
            border: '1px solid #475569',
            backgroundColor: '#334155',
            color: '#fff',
            cursor: 'pointer'
          }}
        >
          <option value="leiden">Leiden Clusters</option>
          <option value="level_3_annot">Level 3 Annotation</option>
          <option value="level_2_annot">Level 2 Annotation</option>
          <option value="organ_unified">Organ</option>
          <option value="donorID_unified">Donor ID</option>
        </select>
        <span style={{ marginLeft: '15px', color: '#94a3b8', fontSize: '14px' }}>
          {getUniqueLabelCounts()} unique values
        </span>
      </div>

      {/* Canvas + Legend */}
      <div style={{ display: 'flex', gap: 16, alignItems: 'flex-start' }}>
        <canvas
          ref={canvasRef}
          width={800}
          height={800}
          style={{
            cursor: 'crosshair',
            borderRadius: '8px',
            boxShadow: '0 4px 6px rgba(0,0,0,0.3)',
          }}
          onMouseMove={handleMouseMove}
          onMouseLeave={handleMouseLeave}
        />
        <div
          style={{
            width: 240,
            maxHeight: 800,
            overflowY: 'auto',
            backgroundColor: '#1e293b',
            borderRadius: 8,
            padding: 12,
            boxShadow: '0 4px 6px rgba(0,0,0,0.3)',
          }}
        >
          <div style={{ fontSize: 12, color: '#94a3b8', marginBottom: 8 }}>
            Hover a label to highlight cells
          </div>
          {legendItems.map(([label, color]) => (
            <div
              key={label}
              onMouseEnter={() => setHoveredLabel(label)}
              onMouseLeave={() => setHoveredLabel(null)}
              style={{
                display: 'flex',
                alignItems: 'center',
                gap: 8,
                padding: '3px 6px',
                borderRadius: 4,
                cursor: 'pointer',
                backgroundColor: hoveredLabel === label ? '#334155' : 'transparent',
              }}
            >
              <span
                style={{
                  width: 12,
                  height: 12,
                  flexShrink: 0,
                  backgroundColor: color,
                  borderRadius: 3,
                  border: '1px solid rgba(255,255,255,0.15)',
                }}
              />
              <span
                style={{
                  fontSize: 12,
                  color: '#e2e8f0',
                  whiteSpace: 'nowrap',
                  overflow: 'hidden',
                  textOverflow: 'ellipsis',
                }}
                title={label}
              >
                {label}
              </span>
            </div>
          ))}
        </div>
      </div>

      {/* Hover info */}
      {hoveredPoint !== null && (
        <div style={{
          marginTop: '20px',
          padding: '15px 20px',
          backgroundColor: '#1e293b',
          borderRadius: '8px',
          boxShadow: '0 4px 6px rgba(0,0,0,0.3)',
          minWidth: '300px'
        }}>
          <div style={{ fontSize: '12px', color: '#94a3b8', marginBottom: '8px' }}>
            Cell #{hoveredPoint}
          </div>
          <div style={{ display: 'grid', gridTemplateColumns: '140px 1fr', gap: '6px', fontSize: '14px' }}>
            <span style={{ color: '#cbd5e1' }}>Leiden:</span>
            <span style={{ color: '#fff', fontWeight: '500' }}>{umapData[hoveredPoint]?.leiden}</span>
            
            <span style={{ color: '#cbd5e1' }}>Level 3:</span>
            <span style={{ color: '#fff', fontWeight: '500' }}>{umapData[hoveredPoint]?.level_3_annot}</span>
            
            <span style={{ color: '#cbd5e1' }}>Level 2:</span>
            <span style={{ color: '#fff', fontWeight: '500' }}>{umapData[hoveredPoint]?.level_2_annot}</span>
            
            <span style={{ color: '#cbd5e1' }}>Organ:</span>
            <span style={{ color: '#fff', fontWeight: '500' }}>{umapData[hoveredPoint]?.organ_unified}</span>
            
            <span style={{ color: '#cbd5e1' }}>Donor:</span>
            <span style={{ color: '#fff', fontWeight: '500' }}>{umapData[hoveredPoint]?.donorID_unified}</span>
          </div>
        </div>
      )}

      {/* Coexpression selector */}
      <div style={{
        marginTop: '40px',
        padding: '20px',
        backgroundColor: '#1e293b',
        borderRadius: '8px',
        boxShadow: '0 4px 6px rgba(0,0,0,0.3)'
      }}>
        <label style={{ marginRight: '10px', fontSize: '16px' }}>
          Coexpression:
        </label>
        <select
          value={selectedCoexpressionKey}
          onChange={(e) => setSelectedCoexpressionKey(e.target.value)}
          style={{
            padding: '8px 12px',
            fontSize: '14px',
            borderRadius: '4px',
            border: '1px solid #475569',
            backgroundColor: '#334155',
            color: '#fff',
            cursor: 'pointer'
          }}
        >
          {coexpressionDatasets.map((dataset) => (
            <option key={dataset.key} value={dataset.key}>
              {formatCoexpressionTitle(dataset.key)}
            </option>
          ))}
        </select>
        <span style={{ marginLeft: '15px', color: '#94a3b8', fontSize: '14px' }}>
          {coexpressionDatasets.length} matched heatmap/network sets
        </span>
      </div>

      {selectedCoexpression && (
        <>
      {/* Coexpression heatmap */}
      <div style={{
        marginTop: '40px',
        padding: '20px',
        backgroundColor: '#1e293b',
        borderRadius: '8px',
        boxShadow: '0 4px 6px rgba(0,0,0,0.3)'
      }}>
        <CoexpressionHeatmap
          heatmap={selectedCoexpression.heatmap}
          title={`Coexpression - ${formatCoexpressionTitle(selectedCoexpression.key)}`}
        />
      </div>

      {/* Coexpression network */}
      <div style={{
        marginTop: '40px',
        padding: '20px',
        backgroundColor: '#1e293b',
        borderRadius: '8px',
        boxShadow: '0 4px 6px rgba(0,0,0,0.3)'
      }}>
        <div style={{ display: 'flex', alignItems: 'center', gap: 10, marginBottom: 14 }}>
          <span style={{ fontSize: 14 }}>Node size by expression:</span>
          {[
            ['network', 'Per-network'],
            ['global', 'Global'],
          ].map(([mode, label]) => (
            <button
              key={mode}
              onClick={() => setExpressionNormMode(mode)}
              style={{
                padding: '6px 12px',
                fontSize: 13,
                borderRadius: 4,
                border: '1px solid #475569',
                backgroundColor: expressionNormMode === mode ? '#38bdf8' : '#334155',
                color: expressionNormMode === mode ? '#0f172a' : '#fff',
                fontWeight: expressionNormMode === mode ? 600 : 400,
                cursor: 'pointer',
              }}
            >
              {label}
            </button>
          ))}
          <span style={{ color: '#94a3b8', fontSize: 12 }}>
            {expressionNormMode === 'network'
              ? 'scaled within this network'
              : 'scaled across all networks'}
          </span>
        </div>
        <CoexpressionNetwork
          // Remount (fresh cytoscape instance) per dataset so nodes are always
          // inserted in that network's own stable element order. Reusing one
          // instance across datasets leaves shared gene nodes (EPCAM, SLC*, …)
          // in navigation-dependent slots, and cose's output depends on node
          // insertion order — which made the same network lay out differently
          // depending on what you viewed before it.
          key={selectedCoexpression.key}
          cyto={selectedCoexpression.cytoscape}
          title={`Coexpression network - ${formatCoexpressionTitle(selectedCoexpression.key)}`}
          expression={nodeExpression[selectedCoexpression.key] || {}}
          normMode={expressionNormMode}
        />
      </div>
        </>
      )}
    </div>
  );
}

export default App;
