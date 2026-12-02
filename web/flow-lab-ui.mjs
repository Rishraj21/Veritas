import {flowModels, evaluateFlow} from './flow-lab.mjs';

const select = document.querySelector('#model');
const fields = document.querySelector('#fields');
const result = document.querySelector('#result');
const groups = new Map();
for (const model of flowModels) {
  if (!groups.has(model.topic)) {
    const group = document.createElement('optgroup');
    group.label = model.topic;
    select.append(group);
    groups.set(model.topic, group);
  }
  groups.get(model.topic).append(new Option(model.title, model.id));
}
function selected() { return flowModels.find(model => model.id === select.value); }
function render() {
  const model = selected();
  document.querySelector('#scope').textContent = model.scope;
  fields.replaceChildren();
  result.replaceChildren();
  for (const [name, value] of model.fields) {
    const label = document.createElement('label');
    const input = document.createElement('input');
    input.type = 'number';
    input.step = 'any';
    input.required = true;
    input.value = value;
    label.append(name, input);
    fields.append(label);
  }
}
select.addEventListener('change', render);
document.querySelector('#compute').addEventListener('submit', event => {
  event.preventDefault();
  try {
    const model = selected();
    const values = evaluateFlow(model.id, Array.from(fields.querySelectorAll('input'), input => input.valueAsNumber));
    const list = document.createElement('dl');
    values.forEach((value, i) => {
      const title = document.createElement('dt'), number = document.createElement('dd');
      title.textContent = model.outputs[i];
      number.textContent = String(Number(value.toPrecision(10)));
      list.append(title, number);
    });
    result.replaceChildren(list);
  } catch (error) { result.textContent = error.message; }
});
render();
