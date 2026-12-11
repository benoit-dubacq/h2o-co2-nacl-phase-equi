// FluidMin: TypeScript port of the original Fortran90 program.

// ============================ NumRepOptim ============================

const R_NRO = 8.314462e-3; // Gas constant in kJ/(mol·K)

// Calculate the Gibbs energy of a two-component mixture
export function gbinSyst(x: number[], options: number[]): number {
  const [tK, w, aA, aB, xsys, xspin1, xspin2] = options;
  const x1 = x[0];
  const x2 = x[1];

  if (x1 <= 0.0 || x1 > xspin1 || x2 < xspin2 || x2 >= 1.0) {
    return 1.0e10; // Large cost for out-of-bounds
  }
  //fractions of components at x1 and x2
  const f1 = (x2 - xsys) / (x2 - x1);
  const f2 = (xsys - x1) / (x2 - x1);

  const Gx1 =
    (1 - x1) * R_NRO * tK * Math.log(1 - x1) +
    x1 * R_NRO * tK * Math.log(x1) +
    (2 * aA * aB * w * x1 * (1 - x1)) / ((aA + aB) * (aA * (1 - x1) + aB * x1));
  const Gx2 =
    (1 - x2) * R_NRO * tK * Math.log(1 - x2) +
    x2 * R_NRO * tK * Math.log(x2) +
    (2 * aA * aB * w * x2 * (1 - x2)) / ((aA + aB) * (aA * (1 - x2) + aB * x2));

  return f1 * Gx1 + f2 * Gx2;
}

// Calculate the Gibbs mixing energy of a two-component mixture
export function gbinmix(x: number, options: number[]): number {
  const [tK, w, aA, aB] = options;
  return (
    (1.0 - x) * R_NRO * tK * Math.log(1.0 - x) +
    x * R_NRO * tK * Math.log(x) +
    (2.0 * aA * aB * w * x * (1.0 - x)) / ((aA + aB) * (aA * (1.0 - x) + aB * x))
  );
}

// Calculate the second derivative of the Gibbs energy of a two-component mixture
export function d2gbinmix(x: number, options: number[]): number {
  const [tK, w, aA, aB] = options;
  return (
    (R_NRO * tK) / (x - x ** 2.0) +
    (4.0 * w * aA ** 2.0 * aB ** 2.0) / ((aA + aB) * (aA * (x - 1.0) - aB * x) ** 3.0)
  );
}

// zbrak, amotry amoeba and amoebaGbin are from Numerical Recipes, they are used in the Nelder-Mead algorithm
export function zbrak(
  x1: number,
  x2: number,
  n: number,
  options: number[]
): { xb1: number[]; xb2: number[]; nb: number } {
  const x: number[] = [];
  for (let i = 0; i <= n; i++) x.push(x1 + ((x2 - x1) * i) / n);
  const f = x.map((xi) => d2gbinmix(xi, options));

  const xb1: number[] = [];
  const xb2: number[] = [];
  let nb = 0;
  for (let i = 0; i < f.length - 1; i++) {
    if (f[i] * f[i + 1] <= 0.0) {
      xb1.push(x[i]);
      xb2.push(x[i + 1]);
      nb++;
    }
  }
  return { xb1, xb2, nb };
}

type Objective = (x: number[], options: number[]) => number;

function amotry(
  fac: number,
  ndim: number,
  p: number[][],
  y: number[],
  ihi: number,
  func: Objective,
  psum: number[],
  options: number[]
): number {
  const fac1 = (1.0 - fac) / ndim;
  const fac2 = fac1 - fac;
  for (let j = 0; j < ndim; j++) {
    let s = 0;
    for (let i = 0; i < p.length; i++) s += p[i][j];
    psum[j] = s;
  }
  const ptry: number[] = [];
  for (let j = 0; j < ndim; j++) ptry.push(psum[j] * fac1 - p[ihi][j] * fac2);
  const ytry = func(ptry, options);
  if (ytry < y[ihi]) {
    y[ihi] = ytry;
    for (let j = 0; j < ndim; j++) {
      psum[j] = psum[j] - p[ihi][j] + ptry[j];
      p[ihi][j] = ptry[j];
    }
  }
  return ytry;
}

export function amoebaGBin(
  p: number[][],
  y: number[],
  ftol: number,
  func: Objective,
  options: number[]
): void {
  const itmax = 50000;
  const TITINY = 1.0e-15;

  if (!(p[0].length === p.length - 1 && p.length - 1 === y.length - 1))
    throw new Error("amoebaGBin: shape mismatch");
  const ndim = p[0].length;
  const psum: number[] = new Array(ndim).fill(0);
  for (let j = 0; j < ndim; j++) {
    let s = 0;
    for (let i = 0; i < p.length; i++) s += p[i][j];
    psum[j] = s;
  }

  let iter = 0;
  while (true) {
    let ilo = 0;
    let ihi = 0;
    for (let i = 1; i < y.length; i++) {
      if (y[i] < y[ilo]) ilo = i;
      if (y[i] > y[ihi]) ihi = i;
    }
    const ytmp = y[ihi];
    y[ihi] = y[ilo];
    let inhi = 0;
    for (let i = 1; i < y.length; i++) if (y[i] > y[inhi]) inhi = i;
    y[ihi] = ytmp;

    const rtol = (2.0 * Math.abs(y[ihi] - y[ilo])) / (Math.abs(y[ihi]) + Math.abs(y[ilo]) + TITINY);

    if (rtol < ftol) {
      const yt = y[0];
      y[0] = y[ilo];
      y[ilo] = yt;
      const pt = p[0];
      p[0] = p[ilo];
      p[ilo] = pt;
      return;
    }

    if (iter >= itmax) throw new Error("itmax exceeded in amoebaGBin - see gbinSyst!");

    let ytry = amotry(-1.0, ndim, p, y, ihi, func, psum, options);
    iter += 1;

    if (ytry <= y[ilo]) {
      ytry = amotry(2.0, ndim, p, y, ihi, func, psum, options);
      iter += 1;
    } else if (ytry >= y[inhi]) {
      const ysave = y[ihi];
      ytry = amotry(0.5, ndim, p, y, ihi, func, psum, options);
      iter += 1;
      if (ytry >= ysave) {
        for (let i = 0; i < p.length; i++)
          for (let j = 0; j < ndim; j++) p[i][j] = 0.5 * (p[i][j] + p[ilo][j]);
        for (let i = 0; i < ndim + 1; i++) {
          if (i !== ilo) y[i] = func(p[i], options);
        }
        iter += ndim;
        for (let j = 0; j < ndim; j++) {
          let s = 0;
          for (let i = 0; i < p.length; i++) s += p[i][j];
          psum[j] = s;
        }
      }
    }
  }
}

export function amoeba(
  p: number[][],
  y: number[],
  ftol: number,
  func: Objective,
  iter: { v: number },
  options: number[]
): void {
  const ITMAX = 5000;
  const TITINY = 1.0e-15;

  if (!(p[0].length === p.length - 1 && p.length - 1 === y.length - 1))
    throw new Error("neldermead: shape mismatch");
  const ndim = p[0].length;
  const psum: number[] = new Array(ndim).fill(0);
  for (let j = 0; j < ndim; j++) {
    let s = 0;
    for (let i = 0; i < p.length; i++) s += p[i][j];
    psum[j] = s;
  }

  while (true) {
    let ilo = 0;
    let ihi = 0;
    for (let i = 1; i < y.length; i++) {
      if (y[i] < y[ilo]) ilo = i;
      if (y[i] > y[ihi]) ihi = i;
    }
    const ytmp = [...y];
    ytmp[ihi] = y[ilo];
    let inhi = 0;
    for (let i = 1; i < ytmp.length; i++) if (ytmp[i] > ytmp[inhi]) inhi = i;

    const rtol = (2.0 * Math.abs(y[ihi] - y[ilo])) / (Math.abs(y[ihi]) + Math.abs(y[ilo]) + TITINY);
    if (rtol < ftol) {
      const yt = y[0];
      y[0] = y[ilo];
      y[ilo] = yt;
      const pt = p[0];
      p[0] = p[ilo];
      p[ilo] = pt;
      return;
    }

    if (iter.v >= ITMAX) throw new Error("ITMAX exceeded in neldermead");

    let ytry = amotry(-1.0, ndim, p, y, ihi, func, psum, options);
    iter.v += 1;

    if (ytry <= y[ilo]) {
      ytry = amotry(2.0, ndim, p, y, ihi, func, psum, options);
      iter.v += 1;
    } else if (ytry >= y[inhi]) {
      const ysave = y[ihi];
      ytry = amotry(0.5, ndim, p, y, ihi, func, psum, options);
      iter.v += 1;
      if (ytry >= ysave) {
        for (let i = 0; i < p.length; i++)
          for (let j = 0; j < ndim; j++) p[i][j] = 0.5 * (p[i][j] + p[ilo][j]);
        for (let i = 0; i < ndim + 1; i++) {
          if (i !== ilo) y[i] = func(p[i], options);
        }
        iter.v += ndim;
        for (let j = 0; j < ndim; j++) {
          let s = 0;
          for (let i = 0; i < p.length; i++) s += p[i][j];
          psum[j] = s;
        }
      }
    }
  }
}

export function neldermead(
  p: number[][],
  y: number[],
  ftol: number,
  func: Objective,
  options: number[]
): number {
  const iter = { v: 0 };
  amoeba(p, y, ftol, func, iter, options);
  return iter.v;
}

// ============================ co2eos ============================

const cs_co2: number[][] = [
  [0.0, 0.0, 0.18261340e7, 0.79224365e2, 0.0, 0.0],
  [0.0, 0.0, 0.0, 0.66560660e-4, 0.57152798e-5, 0.3022236e-9],
  [0.0, 0.0, 0.0, 0.59957845e-2, 0.71669631e-4, 0.62416103e-8],
  [0.0, 0.0, -0.13270279e1, -0.15210731, 0.53654244e-3, -0.71115142e-7],
  [0.0, 0.0, 0.12456776, 0.49045367e1, 0.98220560e-2, 0.55962121e-5],
  [0.0, 0.0, 0.0, 0.75522299, 0.0, 0.0],
  [-0.39344644e12, 0.90918237e8, 0.42776716e6, -0.22347856e2, 0.0, 0.0],
  [0.0, 0.0, 0.40282608e3, 0.11971627e3, 0.0, 0.0],
  [0.0, 0.22995650e8, -0.78971817e5, -0.63376456e2, 0.0, 0.0],
  [0.0, 0.0, 0.95029765e5, 0.18038071e2, 0.0, 0.0],
];

const r_co2 = 8.314462; // Gas constant (J/(mol·K))

// volume of CO2
export function volume_co2(conditions: number[]): number {
  const rho = co2_density(conditions);
  return 1.0 / (10.0 * rho); // rho is in mol/cm³
}

// cost function for density
function dens_co2_obj(rho: number[], options: number[]): number {
  const pbar = options[0]; // Pressure in bar
  const tk = options[1]; // Temperature in K
  const rho_val = rho[0]; // Density in mol/cm³

  const cs_att: number[][] = [];
  for (let i = 0; i < 10; i++) {
    cs_att.push([
      cs_co2[i][0] * tk ** (-4.0),
      cs_co2[i][1] * tk ** (-2.0),
      cs_co2[i][2] * tk ** (-1.0),
      cs_co2[i][3],
      cs_co2[i][4] * tk,
      cs_co2[i][5] * tk ** 2.0,
    ]);
  }

  const c: number[] = [];
  for (let i = 0; i < 10; i++) {
    let s = 0;
    for (let j = 0; j < 6; j++) s += cs_att[i][j];
    c.push(s);
  }

  const pdiv_rt = pbar / (10.0 * r_co2 * tk);

  const term1 = -pdiv_rt + rho_val;
  const term2 = c[0] * rho_val ** 2.0;

  const numerator =
    c[2] + 2.0 * rho_val * c[3] + 3.0 * c[4] * rho_val ** 2.0 + 4.0 * c[5] * rho_val ** 3.0;
  const denominator =
    c[1] + c[2] * rho_val + c[3] * rho_val ** 2.0 + c[4] * rho_val ** 3.0 + c[5] * rho_val ** 4.0;
  const term3 = rho_val ** 2.0 * (numerator / denominator ** 2.0);

  const term4 = c[6] * rho_val ** 2.0 * Math.exp(-c[7] * rho_val);
  const term5 = c[8] * rho_val ** 2.0 * Math.exp(-c[9] * rho_val);

  const residual = term1 + term2 - term3 + term4 + term5;
  return residual ** 2.0;
}

export function co2_density(conditions: number[]): number {
  const pkb = conditions[0]; // Pressure in kbar
  const tk = conditions[1]; // Temperature in K
  const pbar = 1000.0 * pkb; // kbar to bar

  const conditions_dim = [pbar, tk];
  const ftol = 1.0e-7;

  let initial_guess: number;
  if (pbar > 73.8 || tk > 304.2) {
    initial_guess = 0.02;
  } else {
    const pvap =
      73.825 *
      Math.exp(
        11.377371 * (1.0 - tk / 304.21) ** 1.935 -
          6.8849249 * (-1.0 + 304.21 / tk) -
          9.5924263 * (-1.0 + 304.21 / tk) ** 2 +
          13.679755 * (-1.0 + 304.21 / tk) ** 3.0 -
          8.6056439 * (-1.0 + 304.21 / tk) ** 4.0
      );
    initial_guess = pbar < pvap ? 0.0001 : 0.02;
  }

  const p: number[][] = [[initial_guess], [initial_guess * 1.01]];
  const y = [dens_co2_obj([p[0][0]], conditions_dim), dens_co2_obj([p[1][0]], conditions_dim)];

  neldermead(p, y, ftol, dens_co2_obj, conditions_dim);
  return p[0][0];
}

// CO2 fugacity
export function fug_co2(conditions: number[]): number {
  const rho_val = co2_density(conditions);

  const pkb = conditions[0];
  const tk = conditions[1];
  const pbar = pkb * 1000.0;

  const cs_att: number[][] = [];
  for (let i = 0; i < 10; i++) {
    cs_att.push([
      cs_co2[i][0] * tk ** (-4.0),
      cs_co2[i][1] * tk ** (-2.0),
      cs_co2[i][2] * tk ** (-1.0),
      cs_co2[i][3],
      cs_co2[i][4] * tk,
      cs_co2[i][5] * tk ** 2.0,
    ]);
  }
  const c: number[] = [];
  for (let i = 0; i < 10; i++) {
    let s = 0;
    for (let j = 0; j < 6; j++) s += cs_att[i][j];
    c.push(s);
  }

  const ares_div_rt =
    c[0] * rho_val +
    1.0 / (c[1] + c[2] * rho_val + c[3] * rho_val ** 2 + c[4] * rho_val ** 3 + c[5] * rho_val ** 4) -
    1.0 / c[1] -
    (c[6] / c[7]) * (Math.exp(-c[7] * rho_val) - 1.0) -
    (c[8] / c[9]) * (Math.exp(-c[9] * rho_val) - 1.0);

  return (
    Math.log(rho_val) +
    ares_div_rt +
    pbar / (10.0 * r_co2 * tk * rho_val) +
    Math.log(10.0 * r_co2 * tk) -
    1.0
  );
}

// ============================ watereos ============================
// from IAPWS

const w_tc = 647.096; // Critical temperature (K)
const w_rhoc = 322.0; // Critical density (kg/m³)
const w_r = 0.46151805; // Gas constant for water (kJ/kg·K)

const clist: number[] = [
  NaN, NaN, NaN, NaN, NaN, NaN, NaN, 1.0,
  1.0, 1.0, 1.0, 1.0,
  1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0,
  2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0,
  2.0, 2.0, 3.0, 3.0, 3.0, 3.0, 4.0, 6.0, 6.0, 6.0, 6.0, NaN, NaN, NaN,
  NaN, NaN,
];

const dlist: number[] = [
  1.0, 1.0, 1.0, 2.0, 2.0, 3.0, 4.0, 1.0,
  1.0, 1.0, 2.0, 2.0,
  3.0, 4.0, 4.0, 5.0, 7.0, 9.0, 10.0, 11.0, 13.0, 15.0, 1.0, 2.0, 2.0,
  2.0, 3.0, 4.0, 4.0, 4.0, 5.0, 6.0, 6.0, 7.0, 9.0, 9.0, 9.0, 9.0, 9.0,
  10.0, 10.0, 12.0, 3.0, 4.0, 4.0, 5.0, 14.0, 3.0, 6.0, 6.0, 6.0, 3.0,
  3.0, 3.0, NaN, NaN,
];

const tlist: number[] = [
  -0.5, 0.875, 1.0, 0.5, 0.75, 0.375,
  1.0, 4.0, 6.0, 12.0, 1.0,
  5.0, 4.0, 2.0, 13.0, 9.0, 3.0, 4.0, 11.0, 4.0, 13.0, 1.0, 7.0, 1.0,
  9.0, 10.0, 10.0, 3.0, 7.0, 10.0, 10.0, 6.0, 10.0, 10.0, 1.0, 2.0, 3.0,
  4.0, 8.0, 6.0, 9.0, 8.0, 16.0, 22.0, 23.0, 23.0, 10.0, 50.0, 44.0,
  46.0, 50.0, 0.0, 1.0, 4.0, NaN, NaN,
];

const nlist: number[] = [
  0.12533547935523e-1, 0.78957634722828e1,
  -0.87803203303561e1, 0.31802509345418, -0.26145533859358,
  -0.78199751687981e-2, 0.88089493102134e-2, -0.66856572307965,
  0.20433810950965, -0.66212605039687e-4, -0.19232721156002,
  -0.25709043003438, 0.16074868486251, -0.40092828925807e-1,
  0.39343422603254e-6, -0.75941377088144e-5, 0.56250979351888e-3,
  -0.15608652257135e-4, 0.11537996422951e-8, 0.36582165144204e-6,
  -0.13251180074668e-11, -0.62639586912454e-9, -0.10793600908932,
  0.17611491008752e-1, 0.22132295167546, -0.40247669763528,
  0.58083399985759, 0.49969146990806e-2, -0.31358700712549e-1,
  -0.74315929710341, 0.47807329915480, 0.20527940895948e-1,
  -0.13636435110343, 0.14180634400617e-1, 0.83326504880713e-2,
  -0.29052336009585e-1, 0.38615085574206e-1, -0.20393486513704e-1,
  -0.16554050063734e-2, 0.19955571979541e-2, 0.15870308324157e-3,
  -0.16388568342530e-4, 0.43613615723811e-1, 0.34994005463765e-1,
  -0.76788197844621e-1, 0.22446277332006e-1, -0.62689710414685e-4,
  -0.55711118565645e-9, -0.19905718354408, 0.31777497330738,
  -0.11841182425981, -0.31306260323435e2, 0.31546140237781e2,
  -0.25213154341695e4, -0.14874640856724, 0.31806110878444,
];

const w_beta = [150.0, 150.0, 250.0];
const w_gamma = [1.21, 1.21, 1.25];
const w_b = [0.85, 0.95];
const w_c = [28.0, 32.0];
const w_d = [700.0, 800.0];
const w_a = 3.5;
const w_large_beta = 0.3;
const w_large_a = 0.32;
const w_large_b = 0.2;
const w_alpha = 20.0;
const w_epsi = 1.0;

export function volumewater(conditions: number[]): number {
  const rho = waterdensity(conditions);
  return (15.9994 + 2 * 1.00794) / ((10.0 * rho) / 1000.0);
}

export function fugwater(conditions: number[]): number {
  const p_kpa = conditions[0] * 100000.0; // kbar to kPa
  const t_k = conditions[1];

  const rho = waterdensity(conditions);
  const dens = rho / (1000.0 * 18.0153); // kg/m³ to mol/cm³

  const delta = rho / w_rhoc;
  const tau = w_tc / t_k;

  let phir = 0.0;
  for (let i = 0; i < 7; i++) phir += nlist[i] * delta ** dlist[i] * tau ** tlist[i];
  for (let i = 7; i < 51; i++)
    phir += nlist[i] * delta ** dlist[i] * tau ** tlist[i] * Math.exp(-(delta ** clist[i]));
  for (let i = 51; i < 54; i++)
    phir +=
      nlist[i] *
      delta ** dlist[i] *
      tau ** tlist[i] *
      Math.exp(-w_alpha * (delta - w_epsi) ** 2 - w_beta[i - 51] * (tau - w_gamma[i - 51]) ** 2);
  for (let i = 54; i < 56; i++) {
    const theta = 1.0 - tau + w_large_a * ((delta - 1.0) ** 2.0) ** (1.0 / (2.0 * w_large_beta));
    const big_delta = theta ** 2.0 + w_large_b * ((delta - 1.0) ** 2.0) ** w_a;
    const psi = Math.exp(-w_c[i - 54] * (delta - 1.0) ** 2.0 - w_d[i - 54] * (tau - 1.0) ** 2.0);
    phir += nlist[i] * big_delta ** w_b[i - 54] * delta * psi;
  }

  return (
    phir +
    Math.log(dens) +
    (p_kpa / 100.0) / (10.0 * 8.314462 * t_k * dens) +
    Math.log(10.0 * 8.314462 * t_k) -
    1.0
  );
}

export function waterdensity(conditions: number[]): number {
  function denswaterobj(rho: number[], cond: number[]): number {
    const p_kpa = cond[0];
    const t_k = cond[1];

    const delta = rho[0] / w_rhoc;
    const tau = w_tc / t_k;

    let phir_delta = 0.0;
    for (let i = 0; i < 7; i++)
      phir_delta += nlist[i] * dlist[i] * delta ** (dlist[i] - 1.0) * tau ** tlist[i];
    for (let i = 7; i < 51; i++)
      phir_delta +=
        nlist[i] *
        Math.exp(-(delta ** clist[i])) *
        delta ** (dlist[i] - 1.0) *
        tau ** tlist[i] *
        (dlist[i] - clist[i] * delta ** clist[i]);
    for (let i = 51; i < 54; i++)
      phir_delta +=
        nlist[i] *
        delta ** dlist[i] *
        tau ** tlist[i] *
        Math.exp(-w_alpha * (delta - w_epsi) ** 2 - w_beta[i - 51] * (tau - w_gamma[i - 51]) ** 2) *
        (dlist[i] / delta - 2 * w_alpha * (delta - w_epsi));
    for (let i = 54; i < 56; i++) {
      const theta = 1.0 - tau + w_large_a * ((delta - 1.0) ** 2.0) ** (1.0 / (2.0 * w_large_beta));
      const big_delta = theta ** 2.0 + w_large_b * ((delta - 1.0) ** 2.0) ** w_a;
      const psi = Math.exp(-w_c[i - 54] * (delta - 1.0) ** 2.0 - w_d[i - 54] * (tau - 1.0) ** 2.0);

      const dpsi_ddelta = -2.0 * w_c[i - 54] * (delta - 1.0) * psi;
      const dbigdelta_ddelta =
        w_b[i - 54] *
        big_delta ** (w_b[i - 54] - 1.0) *
        (delta - 1.0) *
        (w_large_a *
          theta *
          (2.0 / w_large_beta) *
          ((delta - 1.0) ** 2.0) ** (1.0 / (2.0 * w_large_beta) - 1.0) +
          2.0 * w_large_b * w_a * ((delta - 1.0) ** 2.0) ** (w_a - 1.0));

      phir_delta +=
        nlist[i] * (big_delta ** w_b[i - 54] * (psi + delta * dpsi_ddelta) + dbigdelta_ddelta * delta * psi);
    }

    return (1.0 + delta * phir_delta - p_kpa / (rho[0] * w_r * t_k)) ** 2.0;
  }

  const p = conditions[0] * 100000.0; // kbar to kPa
  const t_k = conditions[1];
  const conditions_dim = [p, t_k];

  const pvap =
    1e-5 *
    Math.exp(
      -2836.5744 / t_k ** 2 -
        6028.076559 / t_k +
        19.54263612 -
        0.02737830188 * t_k +
        1.6261698e-5 * t_k ** 2 +
        7.0229056e-10 * t_k ** 3 -
        1.8680009e-13 * t_k ** 4 +
        2.7150305 * Math.log(t_k)
    ) *
    100.0; // pvap in kPa

  const density_guess = p < pvap ? 10.0 : 1000.0;

  const pp: number[][] = [[density_guess], [density_guess * 1.001]];
  const y = [denswaterobj([pp[0][0]], conditions_dim), denswaterobj([pp[1][0]], conditions_dim)];

  neldermead(pp, y, 1.0e-7, denswaterobj, conditions_dim);

  return pp[0][0];
}

// ============================ Non-ideal interaction parameters ============================
// this is the heart of the activity model

// CO2-NaCl
export function wco2nacl(pkb: number, tk: number): [number, number] {
  const r = 8.314462e-3;
  const done = 50.46293666528664;
  const dtwo = -3.532723355037698;
  const dthree = -0.1525467514747062;
  const dfour = 0.02306707057609801;
  const dfive = -0.4801235974042842;

  const pbar = 1000.0 * pkb;
  const x = Math.log(pbar);

  const w = r * tk * (done + dtwo * x + dthree * tk + dfour * tk * x + dfive * x ** 2);

  const deriv_param = [1.0, x, tk, x * tk, x ** 2];

  const cov_ds: number[][] = [
    [8.148403839600984, -0.9419712311046312, -0.028920192801239503, 0.0057604099533277294, -0.1406780439300984],
    [-0.9419712311046312, 0.2686021778583372, 0.0016363211616156454, -0.00039095413120941773, -0.00927680120486655],
    [-0.028920192801239503, 0.0016363211616156454, 0.00012189293050311037, -0.000023752880915650645, 0.0007866971311358896],
    [0.0057604099533277294, -0.00039095413120941773, -0.000023752880915650645, 4.7251812408010245e-6, -0.00015228377217278442],
    [-0.1406780439300984, -0.00927680120486655, 0.0007866971311358896, -0.00015228377217278442, 0.007016249875572129],
  ];

  const var_ds = [cov_ds[0][0], cov_ds[1][1], cov_ds[2][2], cov_ds[3][3], cov_ds[4][4]];

  let sum_var_ds = 0.0;
  for (let i = 0; i < 5; i++) sum_var_ds += var_ds[i] * deriv_param[i] ** 2;

  let sum_covar_ds = 0.0;
  for (let i = 0; i < 4; i++)
    for (let j = i + 1; j < 5; j++) sum_covar_ds += 2.0 * cov_ds[i][j] * deriv_param[i] * deriv_param[j];

  const var_wco2nacl = (sum_covar_ds + sum_var_ds) * (r * tk);

  return [w, var_wco2nacl];
}

// H2O-CO2
export function wh2oco2(pkb: number, tk: number): [number, number, number] {
  const m_co2 = 44.009;
  const r = 8.314462e-3;

  const rho_co2 = co2_density([pkb, tk]);
  const dc = 1000.0 * m_co2 * rho_co2;

  const dh = waterdensity([pkb, tk]);

  const pc = dc / (r * tk);
  const ph = dh / (r * tk);

  const ks_w = [
    1.0, 0.0, 0.00003523673755105464, -1.3771896743353e-7, 2.2365684513434593e-10,
    -0.027483670839268518, 0.00028638119023642215, -1.393182728887865e-6,
    1.7538136320291042e-9, 0.0, 0.0, 0.025909180044638686, 0.0007859663424532188,
    9.708440316637061e-6, -4.134776731764802e-8, 5.2823424024797224e-11,
    0.0, 0.0, -9.753934004224651e-8, 1.827689653226229e-10,
    -5.762657149786166e-6, 2.2035377878790666e-11,
  ];
  const [k1, k2, k3, k4, k5, k6, k7, k8, k9, k10, k11, k12, k13, k14, k15, k16, k17, k18, k19, k20, k21, k22] = ks_w;

  const numerator_w =
    k1 + k2 * pc + k3 * pc ** 2 + k4 * pc ** 3 +
    k5 * pc ** 4 + k6 * ph + k10 * pc * ph +
    k7 * ph ** 2 + k11 * pc ** 2 * ph ** 2 +
    k8 * ph ** 3 + k9 * ph ** 4;

  const denominator_w =
    k12 + k13 * pc + k14 * pc ** 2 + k15 * pc ** 3 +
    k16 * pc ** 4 + k17 * ph + k21 * pc * ph +
    k18 * ph ** 2 + k22 * pc ** 2 * ph ** 2 +
    k19 * ph ** 3 + k20 * ph ** 4;

  const w = (numerator_w / denominator_w) * r * tk;

  const ks_a = [
    1.0, -0.04594561654443757, -0.0007628317926453319, -6.229876106797394e-7,
    6.175231929410153e-10, 0.0, -0.00004565879115063656, 1.480961757694035e-7,
    -1.3100616086506735e-10, 0.00004374471772733658, 2.7152488857567085e-9,
    -0.6398440569314919, 0.055016465822903, -0.0006789516426367684,
    0.0, 0.0, 0.005294388998244712, -0.000011929398741765865,
    0.0, 1.4401961559251803e-11, -0.0002536019541259353, 0.0,
  ];
  const [a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13, a14, a15, a16, a17, a18, a19, a20, a21, a22] = ks_a;

  const numerator_a =
    a1 + a2 * pc + a3 * pc ** 2 + a4 * pc ** 3 +
    a5 * pc ** 4 + a6 * ph + a10 * pc * ph +
    a7 * ph ** 2 + a11 * pc ** 2 * ph ** 2 +
    a8 * ph ** 3 + a9 * ph ** 4;

  const denominator_a =
    a12 + a13 * pc + a14 * pc ** 2 + a15 * pc ** 3 +
    a16 * pc ** 4 + a17 * ph + a21 * pc * ph +
    a18 * ph ** 2 + a22 * pc ** 2 * ph ** 2 +
    a19 * ph ** 3 + a20 * ph ** 4;

  const a_h2o = 1.0;
  const a_co2 = numerator_a / denominator_a;

  return [w, a_h2o, a_co2];
}

// H2O-NaCl
export function wh2onacl(
  pkb: number,
  tk: number
): [number, number, number, number, number, number, number, number, number] {
  const alpha_nacl_o_stp = 1.0;
  const t_dep_a_nacl_o = -0.0015267175572519084;
  const p_dep_a_nacl_o = -0.0004234981774667679;
  const alpha_nacl_pm_stp = 0.87;
  const t_dep_a_nacl_pm = -0.000559796437659033;
  const p_dep_a_nacl_pm_298k = 2.799219910543493e-6;
  const t_p_dep_a_nacl_pm = 6.478357893119607e-8;
  const w_w_nacl_o_stp = -3.6730730758236425;
  const p_dep_w_w_nacl_o = -0.001376259419628594;
  const p_dep_w_w_nacl_o2 = 0.0007195535642035902;
  const t_dep_w_w_nacl_o = 0.008923302365548;
  const w_w_nacl_pm_stp = -9.847083476502576;
  const p_dep_w_w_nacl_pm = -0.614;
  const p_dep_w_w_nacl_pm2 = 0.0316;
  const t_dep_w_w_nacl_pm = -0.04180222813908087;
  const t_dep_w_w_nacl_pm2 = 0.00019898894805747683;
  const w_nacl_o_nacl_pm = 0.0;

  const cov: number[][] = [
    [1.1151493060848392, -0.00022577182408532612, -0.002837507852331102, -0.00008466360489179576, 0.0005163594406482213, 0.00012212068415476304, -1.3754900002474407e-6, 0.1809695782091573, 0.0017388953455562677, 0.000023686045007566874, -0.04556734335203906, -0.0006688984561209402, -0.0035738783216561305, 9.139892975144099e-6, -8.387691090992425e-7, 3.043054145303593e-8],
    [-0.00022577182408532612, 1.6312991518687573e-7, 5.744686731049313e-7, 7.064307461442946e-8, 9.226060237154157e-7, -1.235971714603126e-7, -2.22594034369395e-9, -0.00006061700536367417, -3.1396542968772737e-7, -5.161187521947547e-9, 8.118968123116216e-6, 1.206888454968378e-7, 2.4404580513834016e-6, -6.301072605524422e-9, -8.19342880343794e-11, 1.535541082243574e-11],
    [-0.002837507852331102, 5.744686731049313e-7, 7.220065464697021e-6, 2.1542244307325374e-7, -1.314077067193679e-6, -3.107271600013972e-7, 3.5005176977592553e-9, -0.0004604825936668293, -4.424486634825189e-6, -6.027201557135e-8, 0.00011595265926285716, 1.7020059106222914e-6, 9.09386473320159e-6, -2.3256846820729423e-8, 2.1342625097899845e-9, -7.743579296932729e-11],
    [-0.00008466360489179576, 7.064307461442946e-8, 2.1542244307325374e-7, 3.10974473554911e-8, 5.338179474308305e-7, -5.4878472113385136e-8, -1.3027489324833588e-9, -0.000023752023388136722, -1.0908899009369157e-7, -1.978559858941007e-9, 1.2777924749157054e-6, 5.195687622776674e-8, 1.0047873300395265e-6, -2.598398944633851e-9, -4.120886573007705e-11, 7.383767332788938e-12],
    [0.0005163594406482213, 9.226060237154157e-7, -1.314077067193679e-6, 5.338179474308305e-7, 0.0002332015810276684, -7.208021422924908e-7, -5.840106699604749e-7, -0.0008564971127667994, 0.00004807384165217395, -6.871643867351793e-7, -0.0015987368577075113, -1.618881422924902e-6, 0.000053754940711462544, -1.4381397035573117e-7, -5.519440316205539e-9, -2.6926483882971806e-10],
    [0.00012212068415476304, -1.235971714603126e-7, -3.107271600013972e-7, -5.4878472113385136e-8, -7.208021422924908e-7, 1.0129975143317724e-7, 1.7283921587809876e-9, 0.00003668140348807714, 1.9986360209041606e-7, 1.9836671716462044e-9, -3.20026563994269e-6, -9.086778368920936e-8, -1.6591204392094879e-6, 4.301002501336556e-9, 8.697762538291302e-11, -2.324207678021581e-11],
    [-1.3754900002474407e-6, -2.22594034369395e-9, 3.5005176977592553e-9, -1.3027489324833588e-9, -5.840106699604749e-7, 1.7283921587809876e-9, 1.4755443297843876e-9, 2.5893676443583933e-6, -1.2213588832350644e-7, 1.7513266403925887e-9, 4.059240744576285e-6, 1.8024340143280729e-9, -1.6039211067193676e-7, 4.1595098472234117e-10, 1.4345759146537547e-11, 7.222456868084071e-13],
    [0.1809695782091573, -0.00006061700536367417, -0.0004604825936668293, -0.000023752023388136722, -0.0008564971127667994, 0.00003668140348807714, 2.5893676443583933e-6, 0.11741114105793271, 0.00034543498911485495, 5.120651859180137e-6, 0.00028892842271258345, -0.00039660344457726225, -0.005563003823646252, 0.000013847714449621944, 1.0288173147473821e-7, -5.212516906286768e-10],
    [0.0017388953455562677, -3.1396542968772737e-7, -4.424486634825189e-6, -1.0908899009369157e-7, 0.00004807384165217395, 1.9986360209041606e-7, -1.2213588832350644e-7, 0.00034543498911485495, 0.00004940380102658622, -6.199035869752444e-7, -0.00019410577347542688, -5.102063790862862e-6, -7.1345282231201594e-6, 1.801204647800555e-8, -2.4436831309622068e-9, -1.904124558060742e-12],
    [0.000023686045007566874, -5.161187521947547e-9, -6.027201557135e-8, -1.978559858941007e-9, -6.871643867351793e-7, 1.9836671716462044e-9, 1.7513266403925887e-9, 5.120651859180137e-6, -6.199035869752444e-7, 9.840140312271186e-9, 1.1077914784247023e-6, 3.79646766817984e-8, -1.7198709684474483e-7, 4.3544455994169917e-10, 5.0221865834249e-12, 1.731236341309418e-12],
    [-0.04556734335203906, 8.118968123116216e-6, 0.00011595265926285716, 1.2777924749157054e-6, -0.0015987368577075113, -3.20026563994269e-6, 4.059240744576285e-6, 0.00028892842271258345, -0.00019410577347542688, 1.1077914784247023e-6, 0.06571427116580632, 2.2446783446638363e-6, -0.0002676252371541505, 6.876251640088909e-7, 5.530628807029786e-8, 1.802229564369773e-9],
    [-0.0006688984561209402, 1.206888454968378e-7, 1.7020059106222914e-6, 5.195687622776674e-8, -1.618881422924902e-6, -9.086778368920936e-8, 1.8024340143280729e-9, -0.00039660344457726225, -5.102063790862862e-6, 3.79646766817984e-8, 2.2446783446638363e-6, 3.3740323387351776e-6, 0.00001810848418972334, -4.4340242630316196e-8, 5.618385765300387e-10, 2.148308085744496e-11],
    [-0.0035738783216561305, 2.4404580513834016e-6, 9.09386473320159e-6, 1.0047873300395265e-6, 0.000053754940711462544, -1.6591204392094879e-6, -1.6039211067193676e-7, -0.005563003823646252, -7.1345282231201594e-6, -1.7198709684474483e-7, -0.0002676252371541505, 0.00001810848418972334, 0.000295256916996048, -7.335814130434789e-7, -1.1332550988142303e-8, 2.897379644771648e-10],
    [9.139892975144099e-6, -6.301072605524422e-9, -2.3256846820729423e-8, -2.598398944633851e-9, -1.4381397035573117e-7, 4.301002501336556e-9, 4.1595098472234117e-10, 0.000013847714449621944, 1.801204647800555e-8, 4.3544455994169917e-10, 6.876251640088909e-7, -4.4340242630316196e-8, -7.335814130434789e-7, 1.8291094099271934e-9, 2.8609925848116596e-11, -7.651015704470928e-13],
    [-8.387691090992425e-7, -8.19342880343794e-11, 2.1342625097899845e-9, -4.120886573007705e-11, -5.519440316205539e-9, 8.697762538291302e-11, 1.4345759146537547e-11, 1.0288173147473821e-7, -2.4436831309622068e-9, 5.0221865834249e-12, 5.530628807029786e-8, 5.618385765300387e-10, -1.1332550988142303e-8, 2.8609925848116596e-11, 2.0131785205450593e-12, -5.28517455182299e-14],
    [3.043054145303593e-8, 1.535541082243574e-11, -7.743579296932729e-11, 7.383767332788938e-12, -2.6926483882971806e-10, -2.324207678021581e-11, 7.222456868084071e-13, -5.212516906286768e-10, -1.904124558060742e-12, 1.731236341309418e-12, 1.802229564369773e-9, 2.148308085744496e-11, 2.897379644771648e-10, -7.651015704470928e-13, -5.28517455182299e-14, 2.6611228538790855e-14],
  ];

  // W H2O - NaCl0
  const w_w_nacl_o =
    w_w_nacl_o_stp + pkb * p_dep_w_w_nacl_o + p_dep_w_w_nacl_o2 * pkb ** 2 + (tk - 298.15) * t_dep_w_w_nacl_o;

  const deriv_w_w_nacl_o = [1.0, pkb, pkb ** 2, tk - 298.15];

  let sum_var = 0.0;
  for (let i = 0; i < 4; i++) sum_var += cov[i][i] * deriv_w_w_nacl_o[i] ** 2;
  let sum_covar = 0.0;
  for (let i = 0; i < 3; i++)
    for (let j = i + 1; j < 4; j++) sum_covar += 2.0 * cov[i][j] * deriv_w_w_nacl_o[i] * deriv_w_w_nacl_o[j];
  const var_w_w_nacl_o = sum_covar + sum_var;

  // W H2O - NaClpm
  let t_dep_term: number;
  if (tk < 400) {
    t_dep_term = (tk - 298.15) * t_dep_w_w_nacl_pm + t_dep_w_w_nacl_pm2 * (tk - 298.15) ** 2;
  } else {
    t_dep_term = (400 - 298.15) * t_dep_w_w_nacl_pm + t_dep_w_w_nacl_pm2 * (400 - 298.15) ** 2;
  }

  const w_w_nacl_pm = w_w_nacl_pm_stp + t_dep_term + pkb * p_dep_w_w_nacl_pm + p_dep_w_w_nacl_pm2 * pkb ** 2;

  const deriv_w_w_nacl_pm = [1.0, tk - 298.15, (tk - 298.15) ** 2, pkb, pkb ** 2];

  sum_var = 0.0;
  for (let i = 0; i < 5; i++) sum_var += cov[i + 7][i + 7] * deriv_w_w_nacl_pm[i] ** 2;
  sum_covar = 0.0;
  for (let i = 0; i < 4; i++)
    for (let j = i + 1; j < 5; j++) sum_covar += 2.0 * cov[i + 7][j + 7] * deriv_w_w_nacl_pm[i] * deriv_w_w_nacl_pm[j];
  const var_w_w_nacl_pm = sum_covar + sum_var;

  // alpha NaCl0
  const a_nacl_o = alpha_nacl_o_stp + p_dep_a_nacl_o * pkb + t_dep_a_nacl_o * (tk - 298.15);

  const deriv_a_nacl_o = [1.0, pkb, tk - 298.15];

  sum_var = 0.0;
  for (let i = 0; i < 3; i++) sum_var += cov[i + 4][i + 4] * deriv_a_nacl_o[i] ** 2;
  sum_covar = 0.0;
  for (let i = 0; i < 2; i++)
    for (let j = i + 1; j < 3; j++) sum_covar += 2.0 * cov[i + 4][j + 4] * deriv_a_nacl_o[i] * deriv_a_nacl_o[j];
  const var_a_nacl_o = sum_covar + sum_var;

  // alpha NaClpm
  const a_nacl_pm =
    alpha_nacl_pm_stp +
    (p_dep_a_nacl_pm_298k + t_p_dep_a_nacl_pm * (tk - 298.15)) * pkb +
    t_dep_a_nacl_pm * (tk - 298.15);

  const deriv_a_nacl_pm = [1.0, tk - 298.15, pkb, pkb * (tk - 298.15)];

  sum_var = 0.0;
  for (let i = 0; i < 4; i++) sum_var += cov[i + 12][i + 12] * deriv_a_nacl_pm[i] ** 2;
  sum_covar = 0.0;
  for (let i = 0; i < 3; i++)
    for (let j = i + 1; j < 4; j++) sum_covar += 2.0 * cov[i + 12][j + 12] * deriv_a_nacl_pm[i] * deriv_a_nacl_pm[j];
  const var_a_nacl_pm = sum_covar + sum_var;

  return [
    w_w_nacl_pm,
    w_w_nacl_o,
    w_nacl_o_nacl_pm,
    a_nacl_pm,
    a_nacl_o,
    var_w_w_nacl_pm,
    var_w_w_nacl_o,
    var_a_nacl_pm,
    var_a_nacl_o,
  ];
}

// uncertainty over H2O-CO2 interaction parameters
export function sigma(conditions: number[]): [number, number] {
  const pkb = conditions[0];
  const tk = conditions[1];

  const m_co2 = 44.009;
  const r = 8.314462e-3;

  const Z22 = () => new Array(22).fill(0.0);
  const cov_js: number[][] = Array.from({ length: 22 }, () => Z22());
  cov_js[1] = [0.0, 0.00008700442722848148, 1.187917239454692e-6, 9.893292652125718e-10, -9.972739628304394e-13, 0.0, 1.8242913882158343e-8, -6.7968603778517e-11, 6.687757648570212e-14, -9.859425509158558e-8, -4.144626416916596e-12, 0.0005241033457666806, -0.00008269490874915328, 1.0780593227727057e-6, 0.0, 0.0, -2.754472869557125e-6, 3.0765264831456628e-9, 0.0, 6.684297080754853e-15, 4.0177289557592427e-7, 0.0];
  cov_js[2] = [0.0, 1.187917239454692e-6, 2.5391004855737534e-8, 1.8953170104228833e-11, -1.7873722517316272e-14, 0.0, 1.3484778873749931e-10, -3.184569401531231e-13, 1.305061171568384e-16, -9.899203735150656e-10, -9.056496205063034e-14, 0.00002418644101421857, -1.7780131814299088e-6, 2.226219008907051e-8, 0.0, 0.0, -1.615518163425486e-7, 2.920567260201366e-10, 0.0, -1.9182723267793767e-16, 7.609117486001093e-9, 0.0];
  cov_js[3] = [0.0, 9.893292652125718e-10, 1.8953170104228833e-11, 1.542978212431385e-14, -1.5368891802153635e-17, 0.0, 1.109468701321308e-13, -2.6809879074313077e-16, 1.171843094699598e-19, -8.979744847444579e-13, -6.776134697924772e-17, 1.7588296554722317e-8, -1.3422093962032605e-9, 1.686274323797913e-11, 0.0, 0.0, -1.1930686964136449e-10, 2.1947393740955287e-13, 0.0, -1.5127914241322698e-19, 5.86832538722592e-12, 0.0];
  cov_js[4] = [0.0, -9.972739628304394e-13, -1.7873722517316272e-14, -1.5368891802153635e-17, 1.5922663038060778e-20, 0.0, -1.1680566952293606e-16, 3.0058985965519014e-19, -1.5937409181119185e-22, 9.451640446008518e-16, 6.389510011947817e-20, -1.624250395185382e-11, 1.2795934819339366e-12, -1.6054930997030154e-14, 0.0, 0.0, 1.1035454136471097e-13, -2.0310130743495036e-16, 0.0, 1.3685132169681811e-22, -5.6702710627776545e-15, 0.0];
  cov_js[6] = [0.0, 1.8242913882158343e-8, 1.3484778873749931e-10, 1.109468701321308e-13, -1.1680566952293606e-16, 0.0, 9.012413552506807e-12, -4.1002700764047836e-14, 4.803133553639355e-17, -2.5372488781639454e-11, -4.3900204071950254e-16, -2.925512909082208e-7, -7.96732812963571e-9, 1.2527667748442956e-10, 0.0, 0.0, 2.816309121094401e-9, -7.165968064530996e-12, 0.0, 1.2679169156451492e-17, 5.5043896310157805e-11, 0.0];
  cov_js[7] = [0.0, -6.7968603778517e-11, -3.184569401531231e-13, -2.6809879074313077e-16, 3.0058985965519014e-19, 0.0, -4.1002700764047836e-14, 1.9238784946548836e-16, -2.3057342413618422e-19, 1.0359983804839943e-13, 9.463817886730917e-19, 1.7591957302790836e-9, 1.3825799551860286e-11, -3.0761489206251044e-13, 0.0, 0.0, -1.615388314266034e-11, 3.9800162836785765e-14, 0.0, -6.63187886826714e-20, -1.5274654646301703e-13, 0.0];
  cov_js[8] = [0.0, 6.687757648570212e-14, 1.305061171568384e-16, 1.171843094699598e-19, -1.5937409181119185e-22, 0.0, 4.803133553639355e-17, -2.3057342413618422e-19, 2.8091268992448577e-22, -1.1129527233655664e-16, -2.433040986560048e-22, -2.4187328214211455e-12, 2.305277027735754e-15, 1.445912890144321e-16, 0.0, 0.0, 2.1776235086735574e-14, -5.289777272678801e-17, 0.0, 8.553761208356334e-23, 9.732423261657484e-17, 0.0];
  cov_js[9] = [0.0, -9.859425509158558e-8, -9.899203735150656e-10, -8.979744847444579e-13, 9.451640446008518e-16, 0.0, -2.5372488781639454e-11, 1.0359983804839943e-13, -1.1129527233655664e-16, 1.287197236276622e-10, 3.3817143569708048e-15, 2.511038748932649e-7, 6.508716941981025e-8, -9.26630925231334e-10, 0.0, 0.0, -3.1791007502584974e-9, 9.580343096141975e-12, 0.0, -2.3276913259254226e-17, -3.5820274614665497e-10, 0.0];
  cov_js[10] = [0.0, -4.144626416916596e-12, -9.056496205063034e-14, -6.776134697924772e-17, 6.389510011947817e-20, 0.0, -4.3900204071950254e-16, 9.463817886730917e-19, -2.433040986560048e-22, 3.3817143569708048e-15, 3.2401735039561317e-19, -8.684234750493175e-11, 6.313383068936992e-12, -7.927865943734428e-14, 0.0, 0.0, 5.838763570395035e-13, -1.0648121052704859e-15, 0.0, 7.346525603836833e-22, -2.6901809155307685e-14, 0.0];
  cov_js[11] = [0.0, 0.0005241033457666806, 0.00002418644101421857, 1.7588296554722317e-8, -1.624250395185382e-11, 0.0, -2.925512909082208e-7, 1.7591957302790836e-9, -2.4187328214211455e-12, 2.511038748932649e-7, -8.684234750493175e-11, 0.05950096110975415, -0.0020292122177833385, 0.00002107312449121733, 0.0, 0.0, -0.00045109314316743045, 9.476155302991713e-7, 0.0, -1.1454442725441085e-12, 7.511538412892692e-6, 0.0];
  cov_js[12] = [0.0, -0.00008269490874915328, -1.7780131814299088e-6, -1.3422093962032605e-9, 1.2795934819339366e-12, 0.0, -7.96732812963571e-9, 1.3825799551860286e-11, 2.305277027735754e-15, 6.508716941981025e-8, 6.313383068936992e-12, -0.0020292122177833385, 0.00013034340576153892, -1.5665486607807473e-6, 0.0, 0.0, 0.000013872419001950095, -2.5879036036862326e-8, 0.0, 2.0253343882976754e-14, -5.534567090872433e-7, 0.0];
  cov_js[13] = [0.0, 1.0780593227727057e-6, 2.226219008907051e-8, 1.686274323797913e-11, -1.6054930997030154e-14, 0.0, 1.2527667748442956e-10, -3.0761489206251044e-13, 1.445912890144321e-16, -9.26630925231334e-10, -7.927865943734428e-14, 0.00002107312449121733, -1.5665486607807473e-6, 1.959643822661632e-8, 0.0, 0.0, -1.4066944498283406e-7, 2.5392015116971645e-10, 0.0, -1.6373967907899004e-16, 6.746302507049011e-9, 0.0];
  cov_js[16] = [0.0, -2.754472869557125e-6, -1.615518163425486e-7, -1.1930686964136449e-10, 1.1035454136471097e-13, 0.0, 2.816309121094401e-9, -1.615388314266034e-11, 2.1776235086735574e-14, -3.1791007502584974e-9, 5.838763570395035e-13, -0.00045109314316743045, 0.000013872419001950095, -1.4066944498283406e-7, 0.0, 0.0, 3.5145121278898784e-6, -7.581212007985856e-9, 0.0, 9.711318644712393e-15, -5.022126002081105e-8, 0.0];
  cov_js[17] = [0.0, 3.0765264831456628e-9, 2.920567260201366e-10, 2.1947393740955287e-13, -2.0310130743495036e-16, 0.0, -7.165968064530996e-12, 3.9800162836785765e-14, -5.289777272678801e-17, 9.580343096141975e-12, -1.0648121052704859e-15, 9.476155302991713e-7, -2.5879036036862326e-8, 2.5392015116971645e-10, 0.0, 0.0, -7.581212007985856e-9, 1.6759240207949485e-11, 0.0, -2.2566627239526905e-17, 9.092406017414963e-11, 0.0];
  cov_js[19] = [0.0, 6.684297080754853e-15, -1.9182723267793767e-16, -1.5127914241322698e-19, 1.3685132169681811e-22, 0.0, 1.2679169156451492e-17, -6.63187886826714e-20, 8.553761208356334e-23, -2.3276913259254226e-17, 7.346525603836833e-22, -1.1454442725441085e-12, 2.0253343882976754e-14, -1.6373967907899004e-16, 0.0, 0.0, 9.711318644712393e-15, -2.2566627239526905e-17, 0.0, 3.342163704080494e-23, -5.861281960919388e-17, 0.0];
  cov_js[20] = [0.0, 4.0177289557592427e-7, 7.609117486001093e-9, 5.86832538722592e-12, -5.6702710627776545e-15, 0.0, 5.5043896310157805e-11, -1.5274654646301703e-13, 9.732423261657484e-17, -3.5820274614665497e-10, -2.6901809155307685e-14, 7.511538412892692e-6, -5.534567090872433e-7, 6.746302507049011e-9, 0.0, 0.0, -5.022126002081105e-8, 9.092406017414963e-11, 0.0, -5.861281960919388e-17, 2.4298907719232355e-9, 0.0];

  const cov_ks: number[][] = Array.from({ length: 22 }, () => Z22());
  cov_ks[2] = [0.0, 0.0, 3.144870210050728e-11, -1.3197892581892327e-13, 2.09051465999424e-16, -4.739152053168983e-9, 7.136978509113833e-11, -4.4787903938670775e-13, 4.902468572150991e-16, 0.0, 0.0, -4.105811390748958e-8, 6.683977097930173e-10, 9.47626179264513e-12, -3.839228251424929e-14, 4.983354020034719e-17, 0.0, 0.0, -4.579749843838573e-14, 6.920648809638936e-17, -4.629021799465371e-12, 1.1484160747248122e-17];
  cov_ks[3] = [0.0, 0.0, -1.3197892581892327e-13, 5.688570312002272e-16, -9.100583862915963e-19, 1.7848305711875114e-11, -2.673562464827037e-13, 1.6798865680528183e-15, -1.7571259776073632e-18, 0.0, 0.0, 1.635381344242722e-10, -2.914776021943031e-12, -3.9284558456144976e-14, 1.6194833592958327e-16, -2.144435437655438e-19, 0.0, 0.0, 1.7669214617158198e-16, -2.5680863781614134e-19, 1.9268238632927595e-14, -4.543054503340974e-20];
  cov_ks[4] = [0.0, 0.0, 2.09051465999424e-16, -9.100583862915963e-19, 1.479581563315502e-21, -2.7910833218691427e-14, 4.188714633664097e-16, -2.6304010195292156e-18, 2.7264132424336082e-21, 0.0, 0.0, -2.510818523271467e-13, 4.580115633405086e-15, 6.216936522910385e-17, -2.570941527633963e-19, 3.470446960827511e-22, 0.0, 0.0, -2.7797084324218077e-19, 4.0099054200211814e-22, -3.031478501460643e-17, 6.899608830407701e-23];
  cov_ks[5] = [0.0, 0.0, -4.739152053168983e-9, 1.7848305711875114e-11, -2.7910833218691427e-14, 1.1275746725229698e-6, -1.6816347437494097e-8, 1.044509436019393e-10, -1.3139019294221302e-13, 0.0, 0.0, 9.144379994344241e-6, -6.917792727628069e-8, -1.4839198853067661e-9, 5.6534784835244446e-12, -7.035861440116395e-15, 0.0, 0.0, 9.590310815526327e-12, -1.6626895595114772e-14, 6.637028045115861e-10, -2.0108371146758794e-15];
  cov_ks[6] = [0.0, 0.0, 7.136978509113833e-11, -2.673562464827037e-13, 4.188714633664097e-16, -1.6816347437494097e-8, 2.5759440157696286e-10, -1.6050214089900044e-12, 2.0071064779963992e-15, 0.0, 0.0, -1.1584825319894709e-7, 1.1558160384456412e-9, 2.233763280666157e-11, -8.494403234910911e-14, 1.0493447849360293e-16, 0.0, 0.0, -1.4845432328078644e-13, 2.55609879651849e-16, -1.0507796219304502e-11, 3.1852842168666644e-17];
  cov_ks[7] = [0.0, 0.0, -4.4787903938670775e-13, 1.6798865680528183e-15, -2.6304010195292156e-18, 1.044509436019393e-10, -1.6050214089900044e-12, 1.0010990000071953e-14, -1.2494751697423876e-17, 0.0, 0.0, 7.078968211196926e-10, -7.370476847599884e-12, -1.3994986640659553e-13, 5.324983048097947e-16, -6.573142525190056e-19, 0.0, 0.0, 9.286201190578022e-16, -1.5953358224608643e-18, 6.623273070649685e-14, -2.0020855205270424e-19];
  cov_ks[8] = [0.0, 0.0, 4.902468572150991e-16, -1.7571259776073632e-18, 2.7264132424336082e-21, -1.3139019294221302e-13, 2.0071064779963992e-15, -1.2494751697423876e-17, 1.6138668130039806e-20, 0.0, 0.0, -9.037382649981693e-13, 6.790814062016557e-15, 1.5412326583240766e-16, -5.74036120315106e-19, 6.957778417738394e-22, 0.0, 0.0, -1.1258415849165494e-18, 2.009223532454372e-21, -7.04899638913527e-17, 2.309651923112212e-22];
  cov_ks[11] = [0.0, 0.0, -4.105811390748958e-8, 1.635381344242722e-10, -2.510818523271467e-13, 9.144379994344241e-6, -1.1584825319894709e-7, 7.078968211196926e-10, -9.037382649981693e-13, 0.0, 0.0, 0.00014032606935112047, -3.73833059911942e-7, -1.2444768135940305e-8, 4.8878997635641125e-11, -6.332703560904003e-14, 0.0, 0.0, 6.338839865583167e-11, -1.120270140805199e-13, 4.3001921621235136e-9, -1.2319212929794598e-14];
  cov_ks[12] = [0.0, 0.0, 6.683977097930173e-10, -2.914776021943031e-12, 4.580115633405086e-15, -6.917792727628069e-8, 1.1558160384456412e-9, -7.370476847599884e-12, 6.790814062016557e-15, 0.0, 0.0, -3.73833059911942e-7, 1.9900018932701613e-8, 1.897077105103052e-10, -7.991984368545677e-13, 1.0308076563381624e-15, 0.0, 0.0, -8.329585964984207e-13, 1.0972591912499802e-15, -1.1181172732813755e-10, 2.6588219168237756e-16];
  cov_ks[13] = [0.0, 0.0, 9.47626179264513e-12, -3.9284558456144976e-14, 6.216936522910385e-17, -1.4839198853067661e-9, 2.233763280666157e-11, -1.3994986640659553e-13, 1.5412326583240766e-16, 0.0, 0.0, -1.2444768135940305e-8, 1.897077105103052e-10, 2.953545921673349e-12, -1.1799915435367197e-14, 1.517624199670661e-17, 0.0, 0.0, -1.42350064317376e-14, 2.162866091330022e-17, -1.4005806107949425e-12, 3.4934651180985065e-18];
  cov_ks[14] = [0.0, 0.0, -3.839228251424929e-14, 1.6194833592958327e-16, -2.570941527633963e-19, 5.6534784835244446e-12, -8.494403234910911e-14, 5.324983048097947e-16, -5.74036120315106e-19, 0.0, 0.0, 4.8878997635641125e-11, -7.991984368545677e-13, -1.1799915435367197e-14, 4.7831714645017034e-17, -6.215535961632931e-20, 0.0, 0.0, 5.489386496846857e-17, -8.185062227630339e-20, 5.6488114062771746e-15, -1.3832692300124735e-20];
  cov_ks[15] = [0.0, 0.0, 4.983354020034719e-17, -2.144435437655438e-19, 3.470446960827511e-22, -7.035861440116395e-15, 1.0493447849360293e-16, -6.573142525190056e-19, 6.957778417738394e-22, 0.0, 0.0, -6.332703560904003e-14, 1.0308076563381624e-15, 1.517624199670661e-17, -6.215535961632931e-20, 8.305713437352831e-23, 0.0, 0.0, -6.84792304720761e-20, 1.0053754860508961e-22, -7.1799381817577e-18, 1.668336015545776e-23];
  cov_ks[18] = [0.0, 0.0, -4.579749843838573e-14, 1.7669214617158198e-16, -2.7797084324218077e-19, 9.590310815526327e-12, -1.4845432328078644e-13, 9.286201190578022e-16, -1.1258415849165494e-18, 0.0, 0.0, 6.338839865583167e-11, -8.329585964984207e-13, -1.42350064317376e-14, 5.489386496846857e-17, -6.84792304720761e-20, 0.0, 0.0, 8.83348583296838e-17, -1.4715200044519891e-19, 6.8947626728178935e-15, -1.97504369730598e-20];
  cov_ks[19] = [0.0, 0.0, 6.920648809638936e-17, -2.5680863781614134e-19, 4.0099054200211814e-22, -1.6626895595114772e-14, 2.55609879651849e-16, -1.5953358224608643e-18, 2.009223532454372e-21, 0.0, 0.0, -1.120270140805199e-13, 1.0972591912499802e-15, 2.162866091330022e-17, -8.185062227630339e-20, 1.0053754860508961e-22, 0.0, 0.0, -1.4715200044519891e-19, 2.552595966381773e-22, -1.01602967867454e-17, 3.1296508951839165e-23];
  cov_ks[20] = [0.0, 0.0, -4.629021799465371e-12, 1.9268238632927595e-14, -3.031478501460643e-17, 6.637028045115861e-10, -1.0507796219304502e-11, 6.623273070649685e-14, -7.04899638913527e-17, 0.0, 0.0, 4.3001921621235136e-9, -1.1181172732813755e-10, -1.4005806107949425e-12, 5.6488114062771746e-15, -7.1799381817577e-18, 0.0, 0.0, 6.8947626728178935e-15, -1.01602967867454e-17, 7.391750975307157e-13, -1.858730148698278e-18];
  cov_ks[21] = [0.0, 0.0, 1.1484160747248122e-17, -4.543054503340974e-20, 6.899608830407701e-23, -2.0108371146758794e-15, 3.1852842168666644e-17, -2.0020855205270424e-19, 2.309651923112212e-22, 0.0, 0.0, -1.2319212929794598e-14, 2.6588219168237756e-16, 3.4934651180985065e-18, -1.3832692300124735e-20, 1.668336015545776e-23, 0.0, 0.0, -1.97504369730598e-20, 3.1296508951839165e-23, -1.858730148698278e-18, 5.315630087352819e-24];

  const rho_co2 = co2_density([pkb, tk]);
  const dc = 1000.0 * m_co2 * rho_co2;
  const dh = waterdensity([pkb, tk]);

  const a = dc / (r * tk);
  const b = dh / (r * tk);

  // Alpha coefficients
  let k1 = 1.0, k2 = -0.04594561654443757, k3 = -0.0007628317926453319, k4 = -6.229876106797394e-7, k5 = 6.175231929410153e-10;
  let k6 = 0.0, k7 = -0.00004565879115063656, k8 = 1.480961757694035e-7, k9 = -1.3100616086506735e-10, k10 = 0.00004374471772733658;
  let k11 = 2.7152488857567085e-9, k12 = -0.6398440569314919, k13 = 0.055016465822903, k14 = -0.0006789516426367684, k15 = 0.0, k16 = 0.0;
  let k17 = 0.005294388998244712, k18 = -0.000011929398741765865, k19 = 0.0, k20 = 1.4401961559251803e-11, k21 = -0.0002536019541259353, k22 = 0.0;

  let denominator = k12 + a * k13 + a ** 2 * k14 + a ** 3 * k15 + a ** 4 * k16 + b * k17 +
    b ** 2 * k18 + b ** 3 * k19 + b ** 4 * k20 + a * b * k21 + a ** 2 * b ** 2 * k22;

  const deriv_alpha: number[] = new Array(22).fill(0.0);
  deriv_alpha[0] = 1.0 / denominator;
  deriv_alpha[1] = a / denominator;
  deriv_alpha[2] = a ** 2 / denominator;
  deriv_alpha[3] = a ** 3 / denominator;
  deriv_alpha[4] = a ** 4 / denominator;
  deriv_alpha[5] = b / denominator;
  deriv_alpha[6] = b ** 2 / denominator;
  deriv_alpha[7] = b ** 3 / denominator;
  deriv_alpha[8] = b ** 4 / denominator;
  deriv_alpha[9] = (a * b) / denominator;
  deriv_alpha[10] = (a ** 2 * b ** 2) / denominator;

  const numerator_alpha = k1 + a * b * k10 + a ** 2 * b ** 2 * k11 + a * k2 + a ** 2 * k3 + a ** 3 * k4 +
    a ** 4 * k5 + b * k6 + b ** 2 * k7 + b ** 3 * k8 + b ** 4 * k9;

  deriv_alpha[11] = -numerator_alpha / denominator ** 2;
  deriv_alpha[12] = (-a * numerator_alpha) / denominator ** 2;
  deriv_alpha[13] = (-(a ** 2) * numerator_alpha) / denominator ** 2;
  deriv_alpha[14] = (-(a ** 3) * numerator_alpha) / denominator ** 2;
  deriv_alpha[15] = (-(a ** 4) * numerator_alpha) / denominator ** 2;
  deriv_alpha[16] = (-b * numerator_alpha) / denominator ** 2;
  deriv_alpha[17] = (-(b ** 2) * numerator_alpha) / denominator ** 2;
  deriv_alpha[18] = (-(b ** 3) * numerator_alpha) / denominator ** 2;
  deriv_alpha[19] = (-(b ** 4) * numerator_alpha) / denominator ** 2;
  deriv_alpha[20] = (-a * b * numerator_alpha) / denominator ** 2;
  deriv_alpha[21] = (-(a ** 2 * b ** 2) * numerator_alpha) / denominator ** 2;

  const n = cov_js.length;
  let sum_var_js = 0.0;
  for (let i = 0; i < n; i++) sum_var_js += cov_js[i][i] * deriv_alpha[i] ** 2;
  let sum_covar_js = 0.0;
  for (let i = 0; i < n - 1; i++)
    for (let j = i + 1; j < n; j++) sum_covar_js += 2.0 * cov_js[i][j] * deriv_alpha[i] * deriv_alpha[j];
  const var_alpha = sum_covar_js + sum_var_js;

  // W coefficients
  k1 = 1.0; k2 = 0.0; k3 = 0.00003523673755105464; k4 = -1.3771896743353e-7; k5 = 2.2365684513434593e-10;
  k6 = -0.027483670839268518; k7 = 0.00028638119023642215; k8 = -1.393182728887865e-6; k9 = 1.7538136320291042e-9; k10 = 0.0;
  k11 = 0.0; k12 = 0.025909180044638686; k13 = 0.0007859663424532188; k14 = 9.708440316637061e-6; k15 = -4.134776731764802e-8; k16 = 5.2823424024797224e-11;
  k17 = 0.0; k18 = 0.0; k19 = -9.753934004224651e-8; k20 = 1.827689653226229e-10; k21 = -5.762657149786166e-6; k22 = 2.2035377878790666e-11;

  denominator = k12 + a * k13 + a ** 2 * k14 + a ** 3 * k15 + a ** 4 * k16 + b * k17 +
    b ** 2 * k18 + b ** 3 * k19 + b ** 4 * k20 + a * b * k21 + a ** 2 * b ** 2 * k22;

  const deriv_w: number[] = new Array(22).fill(0.0);
  deriv_w[0] = 1.0 / denominator;
  deriv_w[1] = a / denominator;
  deriv_w[2] = a ** 2 / denominator;
  deriv_w[3] = a ** 3 / denominator;
  deriv_w[4] = a ** 4 / denominator;
  deriv_w[5] = b / denominator;
  deriv_w[6] = b ** 2 / denominator;
  deriv_w[7] = b ** 3 / denominator;
  deriv_w[8] = b ** 4 / denominator;
  deriv_w[9] = (a * b) / denominator;
  deriv_w[10] = (a ** 2 * b ** 2) / denominator;

  const numerator_w = k1 + a * b * k10 + a ** 2 * b ** 2 * k11 + a * k2 + a ** 2 * k3 + a ** 3 * k4 +
    a ** 4 * k5 + b * k6 + b ** 2 * k7 + b ** 3 * k8 + b ** 4 * k9;

  deriv_w[11] = -numerator_w / denominator ** 2;
  deriv_w[12] = (-a * numerator_w) / denominator ** 2;
  deriv_w[13] = (-(a ** 2) * numerator_w) / denominator ** 2;
  deriv_w[14] = (-(a ** 3) * numerator_w) / denominator ** 2;
  deriv_w[15] = (-(a ** 4) * numerator_w) / denominator ** 2;
  deriv_w[16] = (-b * numerator_w) / denominator ** 2;
  deriv_w[17] = (-(b ** 2) * numerator_w) / denominator ** 2;
  deriv_w[18] = (-(b ** 3) * numerator_w) / denominator ** 2;
  deriv_w[19] = (-(b ** 4) * numerator_w) / denominator ** 2;
  deriv_w[20] = (-a * b * numerator_w) / denominator ** 2;
  deriv_w[21] = (-(a ** 2 * b ** 2) * numerator_w) / denominator ** 2;

  let sum_var_ks = 0.0;
  for (let i = 0; i < n; i++) sum_var_ks += cov_ks[i][i] * deriv_w[i] ** 2;
  let sum_covar_ks = 0.0;
  for (let i = 0; i < n - 1; i++)
    for (let j = i + 1; j < n; j++) sum_covar_ks += 2.0 * cov_ks[i][j] * deriv_w[i] * deriv_w[j];
  const var_w = sum_covar_ks + sum_var_ks;

  return [var_alpha, var_w];
}

// calculate composition of phases in the H2O-CO2 mixture
export function phasediag_h2o_co2(tk: number, w: number, aA: number, aB: number): number[] {
  const conditions = [tk, w, aA, aB];
  const eps = 1.0e-12;
  const x1 = eps;
  const x2 = 1.0 - x1;
  const n_segments = 50;

  let compo_wg = [NaN, NaN];

  const { xb1, xb2, nb } = zbrak(x1, x2, n_segments, conditions);

  if (nb === 2) {
    const options_gbinSyst = [tk, w, aA, aB, xb2[0] + (xb1[1] - xb2[0]) / 2.0, xb2[0], xb1[1]];

    const xs: number[][] = [
      [(2.0 * xb2[0]) / 5.0, xb1[1] + (2.0 * (1.0 - xb1[1])) / 5.0],
      [(3 * xb2[0]) / 5.0, xb1[1] + (3 * (1.0 - xb1[1])) / 5.0],
      [(2.0 * xb2[0]) / 5.0, xb1[1] + (3 * (1.0 - xb1[1])) / 5.0],
    ];

    const ys = [gbinSyst(xs[0], options_gbinSyst), gbinSyst(xs[1], options_gbinSyst), gbinSyst(xs[2], options_gbinSyst)];

    const g_tol = 1.0e-11;
    amoebaGBin(xs, ys, g_tol, gbinSyst, options_gbinSyst);

    compo_wg = [xs[0][0], xs[0][1]];
  } else {
    if (nb > 2) console.warn("More than two roots to d2Gmix/dx2 - not supposed to happen!");
    compo_wg = [NaN, NaN];
  }
  return compo_wg;
}

// ============================ thermodynamic functions ============================

const R_THERMO = 8.314462e-3;
const avo = 6.02214e23;
const kelsq = 2.307e-28;
const bolts = 1.381e-23;
const rhoW0 = 997.0470390177107;
const Beta = 45240.510063909365;

export function t_volume(pkb: number, tk: number, x_co2: number): number {
  const v_h2o = volumewater([pkb, tk]);
  if (x_co2 === 0.0) return v_h2o;
  const v_co2 = volume_co2([pkb, tk]);
  const vxs = vex(pkb, tk, x_co2);
  return (1.0 - x_co2) * v_h2o + x_co2 * v_co2 + vxs;
}

// excess volume
function vex(pkb: number, tk: number, x_co2: number): number {
  return (gex(pkb + 0.001, tk, x_co2) - gex(pkb, tk, x_co2)) / 0.001;
}

// excess Gibbs energy
function gex(pkb: number, tk: number, x_co2: number): number {
  const [w_ab, a_a, a_b] = wh2oco2(pkb, tk);
  return (2.0 * a_a * a_b * w_ab * x_co2 * (1.0 - x_co2)) / ((a_a + a_b) * (a_a * (1.0 - x_co2) + a_b * x_co2));
}

// for dielectric constant
function awgf(pkb: number, tk: number, x_co2: number): number {
  const vol = t_volume(pkb, tk, x_co2);
  return 1.0 + (((1.0 - x_co2) * 1.8015 + x_co2 * 4.401) / vol) *
    (-4.044525 * pkb / tk +
      103.618 / Math.sqrt(tk) +
      75.32165 / (tk - 215) -
      23.23778 / Math.sqrt(tk - 215) -
      3.548184 / Math.sqrt(Math.sqrt(tk - 215)) +
      Math.exp(-1246.311 / tk + 263307.7 / tk ** 2 - 69.28953 * pkb / tk - 20444.73 * pkb / tk ** 2));
}

// dielectric constant
function dielectric_mix(pkb: number, tk: number, x_co2: number): number {
  const vol = t_volume(pkb, tk, x_co2);
  const g = awgf(pkb, tk, x_co2);
  const b = 1.0 + (22.7024 / vol) * (x_co2 * 0.265 + (1.0 - x_co2) * (0.147 + (835.25 * g) / tk));
  return (b + Math.sqrt(8.0 + b ** 2)) / 4.0;
}

// for Debye-Huckel expression in dilute species
function axfunction(pkb: number, tk: number, x_co2: number): number {
  const e = dielectric_mix(pkb, tk, x_co2);
  const v = 1e-5 * t_volume(pkb, tk, x_co2);
  return (Math.sqrt(8 * Math.PI * avo) * kelsq ** 1.5) / (4.606 * bolts ** 1.5 * Math.sqrt(v) * e ** 1.5 * tk ** 1.5);
}
// for Debye-Huckel expression in dilute species
function bxfunction(pkb: number, tk: number, x_co2: number): number {
  const e = dielectric_mix(pkb, tk, x_co2);
  const v = 1e-5 * t_volume(pkb, tk, x_co2);
  return (Math.sqrt(8 * Math.PI * avo * kelsq)) / (Math.sqrt(bolts * v * e * tk) * 1e10);
}

// Debye-Huckel expression for dilute species
export function debyehuckelsolute(pkb: number, tk: number, x_co2: number, ionic: number, za: number, zc: number): number {
  const ax = axfunction(pkb, tk, x_co2);
  const bx = bxfunction(pkb, tk, x_co2);
  return (-za * zc * ax * Math.sqrt(ionic)) / (1.0 + 4.5 * bx * Math.sqrt(ionic));
}

// Debye-Huckel expression for solvent
export function debyehuckelsolvent(pkb: number, tk: number, x_co2: number, ionic: number): number {
  const e = dielectric_mix(pkb, tk, x_co2);
  const v = 1e-5 * t_volume(pkb, tk, x_co2);
  const rad = 4.5e-10;

  const kappa = Math.sqrt((8.0 * avo * Math.PI * kelsq * ionic) / (bolts * v * e * tk));
  const sigma = (3.0 / (kappa * rad) ** 3.0) * (1 + kappa * rad - 1.0 / (1 + kappa * rad) - 2 * Math.log(1 + kappa * rad));

  return (v * kappa ** 3 * sigma) / (8 * Math.PI * avo);
}

// non-ideality function for ASF formalism
export function rtln_gam_asf(prop: number[], Ws: number[][], alphas: number[], l: number): number {
  // l is 0-based here (Julia used 1-based)
  if (prop[l] === 0) return 0.0;

  let fisum = 0.0;
  for (let i = 0; i < prop.length; i++) fisum += prop[i] * alphas[i];
  const filist = prop.map((p, i) => (p * alphas[i]) / fisum);

  let tempact = 0.0;
  const n = prop.length;
  for (let i = 0; i < n - 1; i++) {
    for (let j = i + 1; j < n; j++) {
      const Wstar = (2.0 * Ws[i][j] * alphas[l]) / (alphas[i] + alphas[j]);
      if (i === l) tempact += (1.0 - filist[i]) * filist[j] * Wstar;
      if (j === l) tempact += (1.0 - filist[j]) * filist[i] * Wstar;
      if (i !== l && j !== l) tempact -= filist[i] * filist[j] * Wstar;
    }
  }
  return tempact;
}

// Holland and Powell (1998) function for chemical potential
export function calc_mu_hp98(pkb: number, tk: number, properties: number[]): number {
  const af = 20.0;
  const dkdt = -0.00015;
  const T0 = 298.15;

  const enthalpy = properties[0];
  const entropy = properties[1] / 1000.0;
  const volume = properties[2];
  const cpa = properties[3];
  const cpb = properties[4] * 1e-5;
  const cpc = properties[5];
  const cpd = properties[6];
  const alpha = properties[7] * 1e-5;
  const kappa298 = properties[8];
  const landaut = properties[9];
  const smax = properties[10] / 1000.0;
  const vmax = properties[11];

  const kappa = kappa298 * (1 + dkdt * (tk - T0));
  const tc0 = landaut;

  const add = vmax === 0 ? 0.0 : (pkb * vmax) / smax;
  const tc = tc0 + add;

  const q20 = smax === 0 ? 0.0 : Math.sqrt(1 - T0 / tc0);
  const q2 = tk > tc ? 0.0 : Math.sqrt(1 - tk / tc);

  const hp20 = smax * q20 * tc0 * (1.0 - q20 ** 2 / 3.0);
  const gland = smax * q2 * (tk - tc + (tc * q2 ** 2) / 3.0);

  let addG: number;
  if (volume === 0) {
    if (enthalpy === -241.81) {
      const lnfh = fugwater([pkb, tk]);
      addG = R_THERMO * tk * lnfh;
    } else {
      const lnfc = fug_co2([pkb, tk]);
      addG = R_THERMO * tk * lnfc;
    }
  } else {
    addG =
      (volume + vmax * q20) *
      (1.0 + alpha * (tk - T0 - af * (Math.sqrt(tk) - Math.sqrt(T0)))) *
      ((1 + (4 * pkb) / kappa) ** (3.0 / 4.0) - 1.0) *
      kappa / 3.0;
  }

  return (
    enthalpy + hp20 + cpa * (tk - T0) + (cpb * (tk ** 2 - T0 ** 2)) / 2 - cpc * (1.0 / tk - 1.0 / T0) +
    2 * cpd * (Math.sqrt(tk) - Math.sqrt(T0)) -
    tk * (entropy + smax * q20 + 2.0 * cpa * (Math.log(Math.sqrt(tk)) - Math.log(Math.sqrt(T0))) +
      cpb * (tk - T0) - (cpc / 2.0) * (tk ** (-2) - T0 ** (-2)) - 2.0 * cpd * (tk ** (-0.5) - T0 ** (-0.5))) +
    addG + gland
  );
}

// Evans and Powell (2006) function for chemical potential of dilute species -- mind the formalism!
export function aqgibbs(pkb: number, tk: number, properties: number[], w: number, alpha_aq: number): number {
//  const af = 20.0;
  const dalphadT = 9.62656;
  const alpha0 = 25.728;
//  const T0 = 298.15;

  const enthalpy = properties[0];
  const entropy = properties[1] / 1000.0;
  const volume = properties[2];
  const cpa = properties[3];
  const cpb = properties[4] * 1e-5;
//  const cpc = properties[5];
//  const cpd = properties[6];
//  const alpha = properties[7] * 1e-5;
//  const kappa298 = properties[8];
//  const landaut = properties[9];
//  const smax = properties[10] / 1000.0;
//  const vmax = properties[11];
  const nmol = properties[14];

  const cPstar = cpa - 298.15 * cpb;
  const tkprime = tk <= 500 ? tk : 500.0;

  const rhoW = waterdensity([pkb, tk]);

  const pA = (1.0 / (1.0 + 1000.0 / 18.0153)) ** (1.0 / nmol);
  const trans_chem = -R_THERMO * tk * Math.log(pA) - (2.0 * w) / (1.0 + alpha_aq);

  return (
    enthalpy - tk * entropy + pkb * volume +
    cpb * (298.15 * tk - 298.15 ** 2 / 2 - tk ** 2 / 2) +
    (cPstar / (298.15 * dalphadT * 1e-6)) * (alpha0 * 1e-5 * (tk - 298.15) + (tk / tkprime) * Math.log(rhoW / rhoW0)) -
    (cPstar / (298.15 * dalphadT * 1e-6)) * Beta * (pkb - 0.001) * 1e-6 +
    trans_chem
  );
}

// ============================ viscosity functions ============================

const v_Pi = Math.PI;
const v_eps0 = 1.0 / (4 * v_Pi * 299792458.0 ** 2);
const v_rhoc = 322.0 / 0.018015268;
const v_muDi = 6.138e-30;
const v_k = 1.380658e-23;
const v_avo = 6.0221367e23;
const v_mw = 0.018015268;
const v_tc = 647.096;
const v_mCO2 = 44.009;
const v_mH2O = 18.015;
const v_mustar = 1.0e-6;
const v_rhostar = 322.0;
const v_tstar = 647.096;

export function bando2004(pkb: number, tk: number, molal_co2: number, molal_nacl: number): number {
  const p_mpa = 100.0 * pkb;
  const mass_frac_nacl = ((22.98 + 35.45) * molal_nacl) / ((22.98 + 35.45) * molal_nacl + v_mCO2 * molal_co2 + 1000.0);
  const xc = molal_co2 / (molal_nacl + molal_co2 + 1000.0 / v_mH2O);
  const xcs = p_mpa / (36.1 * p_mpa + 3.87 * tk - 1097.1 + mass_frac_nacl * (196.0 * p_mpa + 26.9 * tk - 8810.0));
  return 1.0 + (xc * (0.2531 - (tk - 273.15) * 4.069 ** (-3))) / xcs;
}

export function ratio_visco(tk: number, ionic: number): number {
  const a0 = -0.21319213;
  const a1 = 0.13651589e-2;
  const a2 = -0.12191756e-5;
  const b0 = 0.69161945e-1;
  const b1 = -0.27292263e-3;
  const b2 = 0.20852448e-6;
  const c0 = -0.25988855e-2;
  const c1 = 0.77989227e-5;

  const Av = a0 + a1 * tk + a2 * tk ** 2;
  const Bv = b0 + b1 * tk + b2 * tk ** 2;
  const Cv = c0 + c1 * tk;

  return Math.exp(Av * ionic + Bv * ionic ** 2 + Cv * ionic ** 3);
}

export function diec_iapws97(pkb: number, tk: number): number {
  const n = [
    0.978224486826, -0.957771379375, 0.237511794148, 0.714692244396,
    -0.298217036956, -0.108863472196, 0.949327488264e-1, -0.980469816509e-2,
    0.165167634970e-4, 0.937359795772e-4, -0.123179218720e-9, 0.196096504426e-2,
  ];
  const i = [1.0, 1.0, 1.0, 2.0, 3.0, 3.0, 4.0, 5.0, 6.0, 7.0, 10.0];
  const j = [0.25, 1.0, 2.5, 1.5, 1.5, 2.5, 2.0, 2.0, 5.0, 0.5, 10.0];

  const density_water = waterdensity([pkb, tk]);
  const rho = density_water / v_mw;

  let g = 1.0 + n[10] * (rho / v_rhoc) * (tk / 228.0 - 1.0) ** (-1.2);
  for (let h = 0; h < 11; h++) g += n[h] * (rho / v_rhoc) ** i[h] * (v_tc / tk) ** j[h];

  const a = (v_avo * v_muDi ** 2 * rho * g) / (v_eps0 * v_k * tk);
  const b = (v_avo * 1.636e-40 * rho) / (3 * v_eps0);

  return (1.0 + a + 5.0 * b + Math.sqrt(9.0 + 2.0 * a + 18.0 * b + a ** 2 + 10.0 * a * b + 9.0 * b ** 2)) / (4.0 - 4.0 * b);
}

export function visco_water(pkb: number, tk: number): number {
  const largeH = [1.67752, 2.20462, 0.6366564, -0.241605];

  const largeHbis: number[][] = [
    [5.20094e-1, 8.50895e-2, -1.08374, -2.89555e-1, 0.0, 0.0],
    [2.22531e-1, 9.99115e-1, 1.88797, 1.26613, 0.0, 1.20573e-1],
    [-2.81378e-1, -9.06851e-1, -7.72479e-1, -4.89837e-1, -2.5704e-1, 0.0],
    [1.61913e-1, 2.57399e-1, 0.0, 0.0, 0.0, 0.0],
    [-3.25372e-2, 0.0, 0.0, 6.98452e-2, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 8.72102e-3, 0.0],
    [0.0, 0.0, 0.0, -4.35673e-3, 0.0, -5.93264e-4],
  ];

  const density_water = waterdensity([pkb, tk]);
  const rhodim = density_water / v_rhostar;

  const tkdim = tk / v_tstar;
  let sum1 = 0.0;
  for (let i = 0; i < 4; i++) sum1 += largeH[i] / tkdim ** i;
  const mu0dim = (100.0 * Math.sqrt(tkdim)) / sum1;

  let si = 0.0;
  for (let i = 0; i < 6; i++) {
    let sj = 0.0;
    for (let j = 0; j < 7; j++) sj += largeHbis[j][i] * (rhodim - 1) ** j;
    si += (1 / tkdim - 1) ** i * sj;
  }

  const mu1dim = Math.exp(rhodim * si);
  const mu2dim = 1.0;

  return v_mustar * mu0dim * mu1dim * mu2dim;
}

export function visco_co2(pkb: number, tk: number): number {
  const a = [0.235156, -0.491266, 0.0521116, 0.0534791, -0.015371];

  const density_co2 = co2_density([pkb, tk]);
  const Rho = 1000.0 * v_mCO2 * density_co2;

  const tkstar = tk / 251.196;

  let gt = 0.0;
  for (let i = 0; i < 5; i++) gt += a[i] * Math.log(tkstar) ** i;
  gt = Math.exp(gt);

  const Eta0t = (1.00697 * Math.sqrt(tk)) / gt;

  const DeltaEtaRhot =
    0.004071119 * Rho +
    0.00007198037 * Rho ** 2 +
    (2.4117e-17 * Rho ** 6) / tkstar ** 3 +
    (2.97107e-23 - 1.62788e-23 / tkstar) * Rho ** 8;

  return Eta0t + DeltaEtaRhot;
}

// ============================ solubility of CO2 in NaCl-rich fluid ============================

export function solub_co2_brine(n_co2: number[], options_solub_co2: number[]): number {
  if (n_co2[0] <= 0.0 || n_co2[0] > 50.0) {
    return 1.0e100;
  } else {
    const r = 8.314462e-3;

//    const pkb = options_solub_co2[0];
    const t_k = options_solub_co2[1];
    const n_nacl_app = options_solub_co2[2];

//    const dh_nacl_pm = options_solub_co2[4];
//    const mu0_nacl_pm = options_solub_co2[5];
//    const mu0_nacl0 = options_solub_co2[6];
    const alphas = options_solub_co2.slice(7, 11);

    const ws: number[][] = Array.from({ length: 4 }, () => new Array(4).fill(0.0));
    for (let i = 0; i < 4; i++) {
      ws[i][0] = options_solub_co2[11 + i];
      ws[i][1] = options_solub_co2[15 + i];
      ws[i][2] = options_solub_co2[19 + i];
      ws[i][3] = options_solub_co2[23 + i];
    }

 //   const solub_co2_w = options_solub_co2[27];
    const solub_w_co2 = options_solub_co2[28];

    const prop_nacl_free = [1.0 - solub_w_co2, solub_w_co2, 0.0, 0.0];

    const mu_gas_phase =
      r * t_k * (solub_w_co2 * Math.log(solub_w_co2) + (1.0 - solub_w_co2) * Math.log(1.0 - solub_w_co2)) +
      prop_nacl_free[0] * rtln_gam_asf(prop_nacl_free, ws, alphas, 0) +
      prop_nacl_free[1] * rtln_gam_asf(prop_nacl_free, ws, alphas, 1);

    const n_h2o_o = 1000.0 / 18.0153;
    let total = n_h2o_o + n_nacl_app + n_co2[0];
    const compo = [n_h2o_o / total, n_nacl_app / total, n_co2[0] / total];
    const x_co2_rich = compo[2] / solub_w_co2;

//    const x_h2o_o = compo[0];
//    const x_nacl_app = compo[1];
//    const x_co2 = compo[2];
    const n_h2o_app = n_h2o_o;

    const options_spec_nacl = options_solub_co2.slice(0, 27);
    options_spec_nacl[2] = n_nacl_app;
    options_spec_nacl[3] = n_co2[0];

    const param: number[][] = [[0.985], [0.985 * 1.001]];

    const y = [spec_nacl([param[0][0]], options_spec_nacl), spec_nacl([param[1][0]], options_spec_nacl)];

    const ftol = 1.0e-6;
    neldermead(param, y, ftol, spec_nacl, options_spec_nacl);

    const x_nap = (param[1][0] + param[0][0]) / 2.0;
    const n_nacl_pm = 2.0 * x_nap * n_nacl_app;
    const n_nacl0 = (1.0 - x_nap) * n_nacl_app;

    total = n_h2o_app + n_nacl_pm + n_nacl0 + n_co2[0];

    const p_co2 = n_co2[0] / total;
    const p_h2o_o = n_h2o_o / total;
    const p_nacl0 = n_nacl0 / total;
    const p_nacl_pm = n_nacl_pm / total;

    const proportions = [p_h2o_o, p_co2, p_nacl0, p_nacl_pm];

    const gid =
      p_co2 * r * t_k * Math.log(p_co2) +
      p_h2o_o * r * t_k * Math.log(p_h2o_o) +
      p_nacl0 * r * t_k * Math.log(p_nacl0) +
      p_nacl_pm * r * t_k * Math.log(p_nacl_pm);

    const gxs =
      proportions[0] * rtln_gam_asf(proportions, ws, alphas, 0) +
      proportions[1] * rtln_gam_asf(proportions, ws, alphas, 1) +
      proportions[2] * rtln_gam_asf(proportions, ws, alphas, 2) +
      proportions[3] * rtln_gam_asf(proportions, ws, alphas, 3);

    const mu_point = gid + gxs;

    return mu_gas_phase * ((0.5 - x_co2_rich) / (1.0 - x_co2_rich)) + mu_point * (0.5 / (1.0 - x_co2_rich));
  }
}

// NaCl speciation
export function spec_nacl(x_nap_dim: number[], options_spec_nacl: number[]): number {
  const x_nap = x_nap_dim[0];

  if (x_nap < 1.0e-6 || x_nap > 0.99999999999) {
    return 1.0e20;
  } else {
    const r = 8.314462e-3;

//    const pkb = options_spec_nacl[0];
    const t_k = options_spec_nacl[1];
    const n_nacl_app = options_spec_nacl[2];
    const n_co2 = options_spec_nacl[3];
    const dh_nacl_pm = options_spec_nacl[4];
    const mu0_nacl_pm = options_spec_nacl[5];
    const mu0_nacl0 = options_spec_nacl[6];
    const alphas = options_spec_nacl.slice(7, 11);

    const ws: number[][] = Array.from({ length: 4 }, () => new Array(4).fill(0.0));
    for (let i = 0; i < 4; i++) {
      ws[i][0] = options_spec_nacl[11 + i];
      ws[i][1] = options_spec_nacl[15 + i];
      ws[i][2] = options_spec_nacl[19 + i];
      ws[i][3] = options_spec_nacl[23 + i];
    }

    const n_h2o_app = 1000.0 / 18.0153;
    const n_h2o_o = n_h2o_app;

    const n_nacl_pm = 2.0 * x_nap * n_nacl_app;
    const n_hlt_liq = (1.0 - x_nap) * n_nacl_app;

    const total = n_h2o_app + n_nacl_pm + n_hlt_liq + n_co2;

    const p_co2 = n_co2 / total;
    const p_h2o_o = n_h2o_o / total;
    const p_hlt_liq = n_hlt_liq / total;
    const p_nacl_pm = n_nacl_pm / total;

//    const aid_h2o_o = p_h2o_o;
    const aid_hlt_liq = p_hlt_liq;
    const aid_nacl_pm = p_nacl_pm;

    const proportions = [p_h2o_o, p_co2, p_hlt_liq, p_nacl_pm];

    const rtln_gam_hlt_liq = rtln_gam_asf(proportions, ws, alphas, 2);
    const mu_hlt_liq = mu0_nacl0 + r * t_k * Math.log(aid_hlt_liq) + rtln_gam_hlt_liq;

    const rtln_gam_nacl_pm = rtln_gam_asf(proportions, ws, alphas, 3);
    const mu_nacl_pm = mu0_nacl_pm + r * t_k * Math.log(aid_nacl_pm) + r * t_k * dh_nacl_pm + rtln_gam_nacl_pm;

    return (2.0 * mu_nacl_pm - mu_hlt_liq) ** 2;
  }
}

// ============================ FluidMin.runFluid ============================
// caller: 1/ checking user input
//         2/ carrying error propagation using 100 runs within uncertainties of activity model for each calculation point
//         3/ crudely formatting output in a table

export function runFluid(
  var_in: number,
  var_out: number,
  var_aux1: number,
  var_aux2: number,
  n_calc: number,
  type_calc: number
): number[][] {
  const R = 8.314462e-3;
  const nH2Oapp = 1000.0 / 18.0153;

  if (var_out < var_in) {
    const tmp = var_in;
    var_in = var_out;
    var_out = tmp;
  }
  const var_diff = (100 * (var_out - var_in)) / var_in;
  if (var_diff < 2) {
    var_out = Math.ceil(var_in * 1.02);
  }

  //const results: number[][] = Array.from({ length: n_calc }, () => new Array(25).fill(0));
  const results: number[][] = Array.from({ length: n_calc }, () => new Array(38).fill(0));
  const delta = (var_out - var_in) / (n_calc - 1.0);

  const conditions: number[][] = Array.from({ length: n_calc }, () => [0, 0, 0]);

  if (type_calc === 2) {
    // varying T
    for (let i = 0; i < n_calc; i++) {
      conditions[i][0] = var_aux1;
      conditions[i][2] = var_aux2;
      conditions[i][1] = var_in + i * delta;
    }
  } else if (type_calc === 1) {
    // varying P
    for (let i = 0; i < n_calc; i++) {
      conditions[i][1] = var_aux1;
      conditions[i][2] = var_aux2;
      conditions[i][0] = var_in + i * delta;
    }
  } else if (type_calc === 3) {
    for (let i = 0; i < n_calc; i++) {
      conditions[i][0] = var_aux1;
      conditions[i][1] = var_aux2;
      conditions[i][2] = var_in + i * delta;
    }
  } else {
    throw new Error("Wrong type_calc argument in FluidMin.runFluid(var_in, var_out, var_aux1, var_aux2, n_calc, type_calc)");
  }

  for (let i_calc = 0; i_calc < n_calc; i_calc++) {
    const pkb = conditions[i_calc][0] / 100.0; // MPa -> kbar
    const tK = 273.15 + conditions[i_calc][1];
    const tC = conditions[i_calc][1];
    const nNaClapp = conditions[i_calc][2];

    const kk1 = 195.27910870306826;
    const kk2 = 90.36072277568843;
    const kk3 = -8.944991890967263;
    const kk4 = -107.92860602097733;

    const valid =
      (pkb > 0.22 && tC < kk1 + kk2 * pkb + kk3 * pkb ** 2 + kk4 * Math.log(pkb) - 5.0) ||
      (pkb < 0.22 &&
        pkb > 0.999 * 1e-8 * Math.exp(
          -2836.5744 / tK ** 2 - 6028.076559 / tK + 19.54263612 -
          0.02737830188 * tK + 1.6261698e-5 * tK ** 2 + 7.0229056e-10 * tK ** 3 -
          1.8680009e-13 * tK ** 4 + 2.7150305 * Math.log(tK)
        ));

    const vCO2 = volume_co2([pkb, tK]);
    const viscCO2 = visco_co2(pkb, tK);
    const vwater = volumewater([pkb, tK]);
    const viscH2O = visco_water(pkb, tK);

    if (valid) {
      const w_WCO2 = wh2oco2(pkb, tK);
      const sigma_WCO2 = sigma([pkb, tK]);
      const StDevW = 2 * Math.sqrt(sigma_WCO2[1]);
      const StDevAlpha = 2 * Math.sqrt(sigma_WCO2[0]);
      let compWG = phasediag_h2o_co2(tK, w_WCO2[0], w_WCO2[1], w_WCO2[2]);

      const n_mc = 100;

      let w_w_nacl_pm = 0, w_w_nacl_o = 0, a_nacl_pm = 0, a_nacl_o = 0;//w_nacl_o_nacl_pm = 0,
      let stDev_w_w_nacl_pm = 0, stDev_w_w_nacl_o = 0, stDev_a_nacl_pm = 0, stDev_a_nacl_o = 0;
      let w_co2_nacl = 0, stDev_w_co2_nacl = 0, DHNaClpm = 0;
      let ionic = 0;
      const propNaCl0 = [-393.42, 79.7, 2.965, 0.072, -0.3223, 0, 0, 50, 66, 0, 0, 0, 0, 0, 1];
      const propNaClpm = [-203.69, 57.565, 0.834, -0.0417156, -0.000208763, 0, 0, 0, 0, 0, 0, 0, 1, 1, 2];
//      const propHalite = [-411.30, 72.10, 2.7020, 0.0452, 1.797, 0, 0, 26.90, 240, 0, 0, 0, 0, 0, 0];

      if (nNaClapp > 0) {
        const ws_as_H2ONaCl = wh2onacl(pkb, tK);
        w_w_nacl_pm = ws_as_H2ONaCl[0];
        w_w_nacl_o = ws_as_H2ONaCl[1];
        //w_nacl_o_nacl_pm = ws_as_H2ONaCl[2];
        a_nacl_pm = ws_as_H2ONaCl[3];
        a_nacl_o = ws_as_H2ONaCl[4];
        stDev_w_w_nacl_pm = 2 * Math.sqrt(ws_as_H2ONaCl[5]);
        stDev_w_w_nacl_o = 2 * Math.sqrt(ws_as_H2ONaCl[6]);
        stDev_a_nacl_pm = 2 * Math.sqrt(ws_as_H2ONaCl[7]);
        stDev_a_nacl_o = 2 * Math.sqrt(ws_as_H2ONaCl[8]);
        const ws_CO2NaCl = wco2nacl(pkb, tK);
        w_co2_nacl = ws_CO2NaCl[0];
        stDev_w_co2_nacl = 2 * Math.sqrt(ws_CO2NaCl[1]);

        ionic = nNaClapp < 0.1 ? nNaClapp / nH2Oapp : 0.1 / nH2Oapp;
        DHNaClpm = debyehuckelsolute(pkb, tK, 0.0, ionic, 1.0, 1.0);
      }

      const result_MC: number[][] = Array.from({ length: n_mc }, () => new Array(9).fill(0));
      const randos: number[][] = Array.from({ length: n_mc }, () =>
        Array.from({ length: 7 }, () => Math.random())
      );
      randos[0] = [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5];

      const optionsSolubCO2: number[] = new Array(29).fill(NaN);
      const nCO2: number[] = new Array(n_mc).fill(NaN);
      const XNapmc: number[] = new Array(n_mc).fill(NaN);
      const xCO2: number[] = new Array(n_mc).fill(NaN);
      const actH2O: number[] = new Array(n_mc).fill(NaN);
      const actNaCl0: number[] = new Array(n_mc).fill(NaN);
      const actNaClpm: number[] = new Array(n_mc).fill(NaN);
      const actCO2: number[] = new Array(n_mc).fill(NaN);
      const compoCO2: number[] = new Array(n_mc).fill(NaN);
      const visco_correc: number[] = new Array(n_mc).fill(NaN);
      const visco_ratio: number[] = new Array(n_mc).fill(NaN);

      for (let i_mc = 0; i_mc < n_mc; i_mc++) {
        const aCO2MC = w_WCO2[2] + (1.0 - 2.0 * randos[i_mc][4]) * StDevAlpha;
        const wWCO2MC = w_WCO2[0] + (1.0 - 2.0 * randos[i_mc][0]) * StDevW;

        compWG = phasediag_h2o_co2(tK, wWCO2MC, 1.0, aCO2MC);
        result_MC[i_mc] = [wWCO2MC, aCO2MC, 0, 0, 0, 0, 0, compWG[0], compWG[1]];
        const sCO2inW = compWG[0];
        const sWinCO2 = compWG[1];
        compoCO2[i_mc] = sWinCO2;

        if (!Number.isNaN(sCO2inW)) {
          let nNaClpm = 0.0;
          let nNaCl0 = 0.0;
          let alphas: number[];
          let Wlist: number[][];

          if (nNaClapp > 0) {
            const w_w_nacl_oMC = w_w_nacl_o + (1.0 - 2.0 * randos[i_mc][1]) * stDev_w_w_nacl_o;
            const w_w_nacl_pmMC = w_w_nacl_pm + (1.0 - 2.0 * randos[i_mc][2]) * stDev_w_w_nacl_pm;
            const w_co2_naclMC = w_co2_nacl + (1.0 - 2.0 * randos[i_mc][3]) * stDev_w_co2_nacl;
            const a_nacl_oMC = a_nacl_o + (1.0 - 2.0 * randos[i_mc][5]) * stDev_a_nacl_o;
            const a_nacl_pmMC = a_nacl_pm + (1.0 - 2.0 * randos[i_mc][6]) * stDev_a_nacl_pm;

            alphas = [1.0, aCO2MC, a_nacl_oMC, a_nacl_pmMC];
            Wlist = [
              [NaN, wWCO2MC, w_w_nacl_oMC, w_w_nacl_pmMC],
              [wWCO2MC, NaN, w_co2_naclMC, w_co2_naclMC],
              [w_w_nacl_oMC, w_co2_naclMC, NaN, 0.0],
              [w_w_nacl_pmMC, w_co2_naclMC, 0.0, NaN],
            ];

            const mu0NaClpm = aqgibbs(pkb, tK, propNaClpm, w_w_nacl_pmMC, a_nacl_pmMC);
            const mu0NaCl0 = calc_mu_hp98(pkb, tK, propNaCl0);

            for (let k = 0; k < 7; k++) optionsSolubCO2[k] = [pkb, tK, nNaClapp, nCO2[i_mc], DHNaClpm, mu0NaClpm, mu0NaCl0][k];
            for (let k = 0; k < 4; k++) optionsSolubCO2[7 + k] = alphas[k];
            for (let k = 0; k < 4; k++) optionsSolubCO2[11 + k] = Wlist[k][0];
            for (let k = 0; k < 4; k++) optionsSolubCO2[15 + k] = Wlist[k][1];
            for (let k = 0; k < 4; k++) optionsSolubCO2[19 + k] = Wlist[k][2];
            for (let k = 0; k < 4; k++) optionsSolubCO2[23 + k] = Wlist[k][3];
            optionsSolubCO2[27] = sCO2inW;
            optionsSolubCO2[28] = sWinCO2;

            const param: number[][] = [[0], [0]];
            const y: number[] = [0, 0];

            param[0][0] = sCO2inW * (1000.0 / 18.0153 / (1.0 - sCO2inW));
            param[1][0] = param[0][0] * 0.9;

            y[0] = solub_co2_brine([param[0][0]], optionsSolubCO2);
            y[1] = solub_co2_brine([param[1][0]], optionsSolubCO2);

            neldermead(param, y, 1.0e-8, solub_co2_brine, optionsSolubCO2);
            nCO2[i_mc] = param[0][0];
            xCO2[i_mc] = param[0][0] / (param[0][0] + nH2Oapp + nNaClapp);

            visco_correc[i_mc] = bando2004(pkb, tK, nCO2[i_mc], nNaClapp);
            visco_ratio[i_mc] = ratio_visco(tK, nNaClapp);

            const optionsSPECNaCl = optionsSolubCO2.slice(0, 27);
            optionsSPECNaCl[2] = nNaClapp;
            optionsSPECNaCl[3] = nCO2[i_mc];

            param[0][0] = 0.985;
            param[1][0] = param[0][0] * 1.001;

            y[0] = spec_nacl([param[0][0]], optionsSPECNaCl);
            y[1] = spec_nacl([param[1][0]], optionsSPECNaCl);

            neldermead(param, y, 1.0e-6, spec_nacl, optionsSPECNaCl);

            XNapmc[i_mc] = (param[1][0] + param[0][0]) / 2.0;
            nNaClpm = 2.0 * XNapmc[i_mc] * nNaClapp;
            nNaCl0 = (1.0 - XNapmc[i_mc]) * nNaClapp;
          } else {
            XNapmc[i_mc] = NaN;
            nNaClpm = 0.0;
            nNaCl0 = 0.0;
            alphas = [1.0, aCO2MC, 1.0, 1.0];
            Wlist = [
              [NaN, wWCO2MC, 0.0, 0.0],
              [wWCO2MC, NaN, 0.0, 0.0],
              [0.0, 0.0, NaN, 0.0],
              [0.0, 0.0, 0.0, NaN],
            ];

            xCO2[i_mc] = sCO2inW;
            const xH2Oo = 1.0 - sCO2inW;
            const coef = nH2Oapp / xH2Oo;
            nCO2[i_mc] = xCO2[i_mc] * coef;
          }

          const ntotal = nH2Oapp + nCO2[i_mc] + nNaCl0 + nNaClpm;
          const proportions = [nH2Oapp / ntotal, nCO2[i_mc] / ntotal, nNaCl0 / ntotal, nNaClpm / ntotal];
          actH2O[i_mc] = Math.exp(rtln_gam_asf(proportions, Wlist, alphas, 0) / (R * tK)) * proportions[0];
          actNaCl0[i_mc] = Math.exp(rtln_gam_asf(proportions, Wlist, alphas, 2) / (R * tK)) * proportions[2];
          actNaClpm[i_mc] = Math.exp(rtln_gam_asf(proportions, Wlist, alphas, 3) / (R * tK)) * proportions[3];
          actCO2[i_mc] = Math.exp(rtln_gam_asf(proportions, Wlist, alphas, 1) / (R * tK)) * proportions[1];
        }
      }

      const nCO2mean = nCO2.reduce((s, v) => s + v, 0) / n_mc;
      const uncertM = Math.sqrt(nCO2.reduce((s, v) => s + (v - nCO2mean) ** 2, 0) / n_mc);

      const xCO2mean = xCO2.reduce((s, v) => s + v, 0) / n_mc;
      const compoCO2mean = compoCO2.reduce((s, v) => s + v, 0) / n_mc;
      const uncerty = [
        Math.sqrt(xCO2.reduce((s, v) => s + (v - xCO2mean) ** 2, 0) / n_mc),
        Math.sqrt(compoCO2.reduce((s, v) => s + (v - compoCO2mean) ** 2, 0) / n_mc),
      ];

      const actH2Omean = actH2O.reduce((s, v) => s + v, 0) / n_mc;
      const uncert_aH2O = Math.sqrt(actH2O.reduce((s, v) => s + (v - actH2Omean) ** 2, 0) / n_mc);

      const actCO2mean = actCO2.reduce((s, v) => s + v, 0) / n_mc;
      const uncert_aCO2 = Math.sqrt(actCO2.reduce((s, v) => s + (v - actCO2mean) ** 2, 0) / n_mc);

      const actNaCl0mean = actNaCl0.reduce((s, v) => s + v, 0) / n_mc;
      const uncert_actNaCl0 = Math.sqrt(actNaCl0.reduce((s, v) => s + (v - actNaCl0mean) ** 2, 0) / n_mc);

      const actNaClpmmean = actNaClpm.reduce((s, v) => s + v, 0) / n_mc;
      const uncert_actNaClpm = Math.sqrt(actNaClpm.reduce((s, v) => s + (v - actNaClpmmean) ** 2, 0) / n_mc);

      const visco_correcmean = visco_correc.reduce((s, v) => s + v, 0) / n_mc;
      const uncert_visco_correc = Math.sqrt(visco_correc.reduce((s, v) => s + (v - visco_correcmean) ** 2, 0) / n_mc);

      const visco_ratiomean = visco_ratio.reduce((s, v) => s + v, 0) / n_mc;
      const uncert_visco_ratio = Math.sqrt(visco_ratio.reduce((s, v) => s + (v - visco_ratiomean) ** 2, 0) / n_mc);

      results[i_calc] = [
  	pkb * 100, tK - 273.15, nNaClapp, nCO2[0], uncertM, xCO2[0], uncerty[0], compoCO2[0], uncerty[1],
  	actH2Omean, uncert_aH2O, actCO2mean, uncert_aCO2, actNaCl0mean, uncert_actNaCl0,
  	actNaClpmmean, uncert_actNaClpm, vwater, vCO2, viscH2O, viscCO2,
  	visco_correcmean, uncert_visco_correc, visco_ratiomean, uncert_visco_ratio,
  	w_WCO2[0], StDevW,
  	w_co2_nacl, stDev_w_co2_nacl,
  	w_w_nacl_o, stDev_w_w_nacl_o,
  	w_w_nacl_pm, stDev_w_w_nacl_pm,
  	w_WCO2[2], StDevAlpha,
  	a_nacl_o, stDev_a_nacl_o,
  	a_nacl_pm, stDev_a_nacl_pm,
	];
    } else {
      results[i_calc] = [
        pkb * 100, tK - 273.15, nNaClapp, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN,
        vwater, vCO2, viscH2O, viscCO2, NaN, NaN, NaN, NaN,
      ];
    }
  }

  return results;
}

