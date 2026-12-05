import {buckinghamPi} from './similarity.mjs';

const form = document.getElementById('pi-form');
const output = document.getElementById('pi-output');
form.addEventListener('submit', event => {
  event.preventDefault();
  try {
    const names = form.elements.variables.value.split(',').map(name => name.trim());
    if (names.some(name => !name) || new Set(names).size !== names.length)
      throw Error('Give each variable a distinct name');
    const matrix = JSON.parse(form.elements.dimensions.value);
    const {rank, basis} = buckinghamPi(matrix);
    if (names.length !== matrix[0].length) throw Error('Supply one variable name per matrix column');
    const lines = [`Rank ${rank}. Independent groups: ${basis.length}.`];
    basis.forEach((vector, i) => {
      const terms = vector.flatMap((power, j) => {
        if (power === 0n) return [];
        return [power === 1n ? names[j] : `${names[j]}^(${power})`];
      });
      lines.push(`Π${i + 1} = ${terms.join(' × ')}`);
    });
    output.textContent = lines.join('\n');
  } catch (error) {
    output.textContent = error.message;
  }
});
