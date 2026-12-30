// Generador pseudoaleatorio con semilla (Mulberry32)
function createRNG(seed) {
  let a = seed >>> 0;
  return function () {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

// Log-gamma aproximada (Lanczos) para combinaciones y factoriales
function lgamma(z) {
  const g = 7;
  const p = [
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7
  ];
  if (z < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * z)) - lgamma(1 - z);
  z -= 1;
  let x = p[0];
  for (let i = 1; i < g + 2; i++) x += p[i] / (z + i);
  const t = z + g + 0.5;
  return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
}

function logComb(n, k) {
  if (k < 0 || k > n) return -Infinity;
  return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1);
}

function binomPMF(k, n, p) {
  return Math.exp(logComb(n, k) + k * Math.log(p) + (n - k) * Math.log(1 - p));
}

function poissonPMF(k, lambda) {
  return Math.exp(k * Math.log(lambda) - lambda - lgamma(k + 1));
}

// Simulación del llenado de un álbum (sin repetición dentro del paquete)
function cuantosPaquetes(figusTotal, figusPaquete, rng) {
  const album = new Uint8Array(figusTotal);
  let faltantes = figusTotal;
  let paquetes = 0;

  while (faltantes > 0) {
    const elegidas = new Set();
    while (elegidas.size < figusPaquete) {
      elegidas.add(Math.floor(rng() * figusTotal));
    }
    for (const f of elegidas) {
      if (album[f] === 0) {
        album[f] = 1;
        faltantes--;
      }
    }
    paquetes++;
  }
  return paquetes;
}

const charts = {};
function renderChart(id, config) {
  if (charts[id]) charts[id].destroy();
  charts[id] = new Chart(document.getElementById(id).getContext("2d"), config);
}

function ejecutarSimulacion() {
  const seed = parseInt(document.getElementById("semilla").value, 10) || 2022;
  const N = parseInt(document.getElementById("n-reps").value, 10) || 1000;
  const figusTotal = Math.max(10, parseInt(document.getElementById("figus-total").value, 10) || 860);
  const figusPaquete = Math.min(figusTotal, Math.max(1, parseInt(document.getElementById("figus-paquete").value, 10) || 5));

  const rng = createRNG(seed);
  const muestras = [];
  for (let i = 0; i < N; i++) {
    muestras.push(cuantosPaquetes(figusTotal, figusPaquete, rng));
  }

  const promedio = muestras.reduce((a, b) => a + b, 0) / N;
  const varianzaPop = muestras.reduce((a, b) => a + (b - promedio) ** 2, 0) / N;
  const stdMuestral = Math.sqrt(muestras.reduce((a, b) => a + (b - promedio) ** 2, 0) / (N - 1));
  const stdError = stdMuestral / Math.sqrt(N);
  const z95 = 1.96; // Aproximación t para N grande
  const icInf = promedio - z95 * stdError;
  const icSup = promedio + z95 * stdError;
  const minP = Math.min(...muestras);
  const maxP = Math.max(...muestras);

  const gamma = 0.57721;
  const esperanzaTeo = (figusTotal / figusPaquete) * (Math.log(figusTotal) + gamma);

  document.getElementById("status-msg").textContent =
    `✔️ Simulación completada con N=${N}, Semilla=${seed} (${figusTotal} figuritas, ${figusPaquete} por paquete).`;
  document.getElementById("m-prom").textContent = `${promedio.toFixed(2)} paq.`;
  document.getElementById("m-teo").textContent = `${esperanzaTeo.toFixed(2)} paq.`;
  document.getElementById("m-var").textContent = varianzaPop.toFixed(2);
  document.getElementById("m-ic").textContent = `[${icInf.toFixed(2)}, ${icSup.toFixed(2)}]`;
  document.getElementById("m-minmax").textContent = `${minP} / ${maxP}`;

  // Tabla de probabilidades simuladas
  const umbral = Math.floor(promedio) + 1;
  const cMenos = muestras.filter((x) => x < umbral).length;
  const cMas = muestras.filter((x) => x > umbral).length;
  const cMin = muestras.filter((x) => x === minP).length;

  document.getElementById("prob-events-body").innerHTML = `
    <tr>
      <td>Completar con menos de ${umbral} paquetes</td>
      <td><strong>${(cMenos / N).toFixed(2)}</strong> (${cMenos}/${N})</td>
    </tr>
    <tr>
      <td>Completar con más de ${umbral} paquetes</td>
      <td><strong>${(cMas / N).toFixed(2)}</strong> (${cMas}/${N})</td>
    </tr>
    <tr>
      <td>Completar con el mínimo (${minP}) paquetes</td>
      <td><strong>${(cMin / N).toFixed(2)}</strong> (${cMin}/${N})</td>
    </tr>
  `;

  // Tabla con las primeras 300 muestras (10 columnas)
  const limite = Math.min(300, N);
  let rowsHTML = "";
  for (let i = 0; i < limite; i += 10) {
    const celdas = muestras
      .slice(i, Math.min(i + 10, limite))
      .map((v) => `<td>${v}</td>`)
      .join("");
    rowsHTML += `<tr>${celdas}</tr>`;
  }
  document.getElementById("samples-body").innerHTML = rowsHTML;

  // Histograma Monte Carlo (barras celestes y blancas alternadas)
  const numBins = N >= 500 ? 28 : 18;
  const binWidth = (maxP - minP) / numBins || 1;
  const counts = new Array(numBins).fill(0);
  const labels = [];
  for (let i = 0; i < numBins; i++) {
    const inicio = Math.round(minP + i * binWidth);
    labels.push(`${inicio}`);
  }
  muestras.forEach((v) => {
    let idx = Math.floor((v - minP) / binWidth);
    if (idx >= numBins) idx = numBins - 1;
    counts[idx]++;
  });

  renderChart("histChart", {
    type: "bar",
    data: {
      labels,
      datasets: [
        {
          label: "Frecuencia (paquetes necesarios)",
          data: counts,
          backgroundColor: counts.map((_, i) => (i % 2 === 0 ? "#74ACDF" : "#FFFFFF")),
          borderColor: "#0D3B66",
          borderWidth: 1
        }
      ]
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      scales: {
        x: { title: { display: true, text: "Cantidad de Paquetes Comprados" } },
        y: { title: { display: true, text: "Frecuencia" }, beginAtZero: true }
      }
    }
  });

  // Distribución Uniforme U(10, 20)
  const a = 10, b = 20, scale = b - a;
  const pdfVal = 1 / scale;
  const cdfVal = (17.5 - a) / scale;
  const espU = (a + b) / 2;
  const varU = (scale ** 2) / 12;
  document.getElementById("uniform-summary").textContent =
    `PDF en x=15: ${pdfVal.toFixed(2)} | CDF P(X ≤ 17.5): ${cdfVal.toFixed(2)} | E[X] = ${espU.toFixed(1)} | Var[X] = ${varU.toFixed(2)}`;

  const uLabels = [];
  const uPDF = [];
  const uCDF = [];
  for (let x = 8; x <= 22; x += 0.5) {
    uLabels.push(x.toFixed(1));
    uPDF.push(x >= a && x <= b ? pdfVal : 0);
    uCDF.push(x < a ? 0 : x > b ? 1 : (x - a) / scale);
  }

  renderChart("uniformPdfChart", {
    type: "line",
    data: {
      labels: uLabels,
      datasets: [{ label: "PDF Uniforme U(10, 20)", data: uPDF, borderColor: "#0D3B66", backgroundColor: "rgba(116,172,223,0.35)", fill: true, pointRadius: 0 }]
    },
    options: { responsive: true, maintainAspectRatio: false, scales: { y: { min: 0, max: 0.14 } } }
  });

  renderChart("uniformCdfChart", {
    type: "line",
    data: {
      labels: uLabels,
      datasets: [{ label: "CDF Uniforme P(X ≤ x)", data: uCDF, borderColor: "#3A7DC0", backgroundColor: "rgba(58,125,192,0.12)", fill: true, pointRadius: 0 }]
    },
    options: { responsive: true, maintainAspectRatio: false, scales: { y: { min: 0, max: 1.05 } } }
  });

  // Distribuciones clásicas (Homenaje a Lio Messi - Figu N° 19)
  const probNoMessi = Math.exp(logComb(figusTotal - 1, figusPaquete) - logComb(figusTotal, figusPaquete));
  const pMessi = 1 - probNoMessi;
  const pIndividual = 1 / figusTotal;
  const nIntentos = 30;
  const lambdaRep = 1.5;

  document.getElementById("messi-summary").textContent =
    `P(una figurita al azar sea Messi) = ${pIndividual.toFixed(5)} | P(el paquete de ${figusPaquete} traiga a Messi) = ${pMessi.toFixed(5)}`;

  document.getElementById("messi-cards").innerHTML = `
    <div class="card metric"><span class="metric-label">Bernoulli (1 paquete)</span><strong class="metric-value small-val">E[X]=${pMessi.toFixed(4)}</strong></div>
    <div class="card metric"><span class="metric-label">Binomial (k=3, n=30)</span><strong class="metric-value small-val">${binomPMF(3, nIntentos, pMessi).toFixed(5)}</strong></div>
    <div class="card metric"><span class="metric-label">Geométrica (k=10)</span><strong class="metric-value small-val">${(Math.pow(1 - pMessi, 9) * pMessi).toFixed(5)}</strong></div>
    <div class="card metric"><span class="metric-label">Poisson (k=4, λ=1.5)</span><strong class="metric-value small-val">${poissonPMF(4, lambdaRep).toFixed(5)}</strong></div>
  `;

  renderChart("bernChart", {
    type: "bar",
    data: {
      labels: ["0 (No salió)", "1 (¡Salió Messi!)"],
      datasets: [{ label: "Bernoulli PMF", data: [1 - pMessi, pMessi], backgroundColor: ["#cfe3f5", "#74ACDF"], borderColor: "#0D3B66", borderWidth: 1 }]
    },
    options: { responsive: true, maintainAspectRatio: false }
  });

  const bLabels = Array.from({ length: 8 }, (_, k) => k);
  renderChart("binomChart", {
    type: "bar",
    data: {
      labels: bLabels,
      datasets: [{ label: "Binomial PMF (n=30)", data: bLabels.map((k) => binomPMF(k, nIntentos, pMessi)), backgroundColor: "#74ACDF", borderColor: "#0D3B66", borderWidth: 1 }]
    },
    options: { responsive: true, maintainAspectRatio: false }
  });

  const gLabels = Array.from({ length: 25 }, (_, i) => i + 1);
  renderChart("geomChart", {
    type: "bar",
    data: {
      labels: gLabels,
      datasets: [{ label: "Geométrica PMF (1er éxito)", data: gLabels.map((k) => Math.pow(1 - pMessi, k - 1) * pMessi), backgroundColor: "#3A7DC0" }]
    },
    options: { responsive: true, maintainAspectRatio: false }
  });

  const pLabels = Array.from({ length: 10 }, (_, k) => k);
  renderChart("poissonChart", {
    type: "bar",
    data: {
      labels: pLabels,
      datasets: [{ label: "Poisson PMF (λ=1.5 repetidas)", data: pLabels.map((k) => poissonPMF(k, lambdaRep)), backgroundColor: "#D4A017" }]
    },
    options: { responsive: true, maintainAspectRatio: false }
  });
}

document.getElementById("python-source").textContent = `FIGUS_TOTAL = 860
FIGUS_PAQUETE = 5
N_REPETICIONES = 1000

def crear_album(figus_total):
    return np.zeros(figus_total, dtype=int)

def comprar_paquete(figus_total, figus_paquete):
    return rd.sample(range(figus_total), figus_paquete)

def pegar_figus(album, paquete):
    for figu in paquete:
        album[figu] = 1

def album_incompleto(album):
    return 0 in album

def cuantos_paquetes(figus_total, figus_paquete):
    album = crear_album(figus_total)
    paquetes_comprados = 0
    while album_incompleto(album):
        paquete = comprar_paquete(figus_total, figus_paquete)
        pegar_figus(album, paquete)
        paquetes_comprados += 1
    return paquetes_comprados`;

document.getElementById("btn-run").addEventListener("click", ejecutarSimulacion);
window.addEventListener("DOMContentLoaded", ejecutarSimulacion);
