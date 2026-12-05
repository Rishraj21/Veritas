// Scalar descriptors use the same SI validators and result checks as the other calculators.
export function similarityModels({finite, pos, nonneg}) {
  const rho = ['Density', 'kg/m³', 1000];
  const speed = ['Characteristic speed', 'm/s', 2];
  const length = ['Characteristic length', 'm', 0.1];
  const lengthRatio = ['Length, model / prototype', '1', 0.25];
  const euler = (dp, r, u) => finite(dp) / pos(r) / pos(u) / u;
  return [
    ['reynolds', 'Reynolds number', '1', 'Re = ρUL / μ',
      [rho, speed, length, ['Dynamic viscosity', 'Pa·s', 0.001]],
      (r, u, l, mu) => pos(r) * nonneg(u) * pos(l) / pos(mu)],
    ['froude', 'Froude number', '1', 'Fr = U / √(gL)',
      [speed, length, ['Gravity', 'm/s²', 9.80665]],
      (u, l, g) => nonneg(u) / Math.sqrt(pos(g)) / Math.sqrt(pos(l))],
    ['mach', 'Mach number', '1', 'Ma = U / a',
      [speed, ['Local sound speed', 'm/s', 343]], (u, a) => nonneg(u) / pos(a)],
    ['weber', 'Weber number', '1', 'We = ρU²L / σ',
      [rho, speed, length, ['Surface tension', 'N/m', 0.072]],
      (r, u, l, sigma) => pos(r) * nonneg(u) * u * pos(l) / pos(sigma)],
    ['euler', 'Euler number', '1', 'Eu = Δp / (ρU²)',
      [['Signed pressure difference', 'Pa', 2000], rho, speed], euler],
    ['strouhal', 'Strouhal number', '1', 'St = fL / U',
      [['Frequency', 'Hz', 4], length, speed], (f, l, u) => nonneg(f) * pos(l) / pos(u)],
    ['cavitation', 'Cavitation number', '1', 'σc = (p − pv) / (½ρU²)',
      [['Reference absolute pressure', 'Pa', 101325], ['Absolute vapor pressure', 'Pa', 2300], rho, speed],
      (p, pv, r, u) => 2 * euler(nonneg(p) - nonneg(pv), r, u)],
    ['reynolds_speed_ratio', 'Scale model speed at equal Reynolds number', '1', 'Um / Up = (νm / νp) / (Lm / Lp)',
      [lengthRatio, ['Kinematic viscosity, model / prototype', '1', 1]], (l, nu) => pos(nu) / pos(l)],
    ['froude_speed_ratio', 'Scale model speed at equal Froude number', '1', 'Um / Up = √[(gm / gp)(Lm / Lp)]',
      [lengthRatio, ['Gravity, model / prototype', '1', 1]], (l, g) => Math.sqrt(pos(l)) * Math.sqrt(pos(g))],
  ];
}

function gcd(a, b) {
  while (b !== 0n) [a, b] = [b, a % b];
  return a < 0n ? -a : a;
}

// Fraction-free Gauss–Jordan elimination. BigInt keeps every zero test exact.
export function buckinghamPi(matrix) {
  if (!Array.isArray(matrix) || matrix.length < 1 || matrix.length > 7)
    throw Error('Supply 1–7 dimension rows');
  const width = matrix[0]?.length;
  if (!Number.isInteger(width) || width < 1 || width > 32)
    throw Error('Supply 1–32 variable columns');
  const rows = Array.from(matrix, row => {
    if (!Array.isArray(row) || row.length !== width) throw Error('Supply a rectangular matrix');
    return Array.from(row, x => {
      if (!Number.isInteger(x) || Math.abs(x) > 64) throw Error('Exponents must be integers between -64 and 64');
      return BigInt(x);
    });
  });
  const pivots = [];
  for (let col = 0; col < width; col++) {
    const rank = pivots.length;
    const pivot = rows.findIndex((row, i) => i >= rank && row[col] !== 0n);
    if (pivot < 0) continue;
    [rows[rank], rows[pivot]] = [rows[pivot], rows[rank]];
    const lead = rows[rank][col];
    for (let i = 0; i < rows.length; i++) {
      const factor = rows[i][col];
      if (i === rank || factor === 0n) continue;
      const row = rows[i].map((x, j) => lead * x - factor * rows[rank][j]);
      const divisor = row.reduce(gcd, 0n) || 1n;
      rows[i] = row.map(x => x / divisor);
    }
    pivots.push(col);
  }

  const basis = [];
  for (let free = 0; free < width; free++) {
    if (pivots.includes(free)) continue;
    const scale = pivots.reduce((acc, col, i) => {
      const diagonal = rows[i][col];
      const positive = diagonal < 0n ? -diagonal : diagonal;
      return acc / gcd(acc, positive) * positive;
    }, 1n);
    const vector = Array(width).fill(0n);
    vector[free] = scale;
    pivots.forEach((col, i) => { vector[col] = -rows[i][free] * scale / rows[i][col]; });
    const divisor = vector.reduce(gcd, 0n);
    basis.push(vector.map(x => x / divisor));
  }
  return {rank: pivots.length, basis};
}
