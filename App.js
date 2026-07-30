import React, { useState, useEffect, useRef } from 'react';
import umapDataJson from './umap_data.json';  // <- Import the JSON file

function App() {
  const [umapData, setUmapData] = useState([]);
  const [hoveredPoint, setHoveredPoint] = useState(null);
  const [selectedLabelType, setSelectedLabelType] = useState('leiden');
  const canvasRef = useRef(null);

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
      y: ((p.y - yMin) / (yMax - yMin)) * 0.9 + 0.05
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

    // Draw points
    umapData.forEach((point, idx) => {
      const x = point.x * width;
      const y = point.y * height;
      
      // Get color based on selected label type
      const label = point[selectedLabelType];
      ctx.fillStyle = colorMap[label] || '#888888';
      
      if (hoveredPoint === idx) {
        ctx.beginPath();
        ctx.arc(x, y, 8, 0, 2 * Math.PI);
        ctx.fillStyle = '#fbbf24';
        ctx.fill();
        ctx.strokeStyle = '#fff';
        ctx.lineWidth = 2;
        ctx.stroke();
      } else {
        ctx.beginPath();
        ctx.arc(x, y, 5, 0, 2 * Math.PI);
        ctx.fill();
        ctx.strokeStyle = 'rgba(255,255,255,0.2)';
        ctx.lineWidth = 1;
        ctx.stroke();
      }
    });
  }, [umapData, hoveredPoint, selectedLabelType]);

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

      {/* Canvas */}
      <canvas
        ref={canvasRef}
        width={800}
        height={800}
        style={{ 
          cursor: 'crosshair',
          borderRadius: '8px',
          boxShadow: '0 4px 6px rgba(0,0,0,0.3)'
        }}
        onMouseMove={handleMouseMove}
        onMouseLeave={handleMouseLeave}
      />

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
    </div>
  );
}

export default App;