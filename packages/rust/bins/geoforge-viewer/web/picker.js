// A drop-down of many: a button that opens a search bar over the names in order. One box serves
// every such button, above the page, so a panel drawn again leaves it open.
import { $, esc } from '/core.js';

const box = document.createElement('div');
box.id = 'picker';
box.popover = 'auto';
box.innerHTML = '<input type="search" autocomplete="off" role="combobox" aria-expanded="true" aria-controls="picks"><div id="picks" role="listbox"></div>';
document.body.append(box);
const [input, list] = box.children;
// What it is open for: { id, items, top, value, chosen }, those found, and which Enter takes.
let now = null;
let found = [];
let at = 0;
// The button pressed had it open already.
let again = false;

const isOpen = (id) => box.matches(':popover-open') && now.id === id;

function mark() {
  [...list.querySelectorAll('button')].forEach((b, k) => b.classList.toggle('at', k === at));
  const b = list.querySelector('.at');
  if (b) { input.setAttribute('aria-activedescendant', b.id); b.scrollIntoView({ block: 'nearest' }); }
}

function fill() {
  const typed = input.value.trim().toLowerCase();
  found = now.items.filter((i) => `${i.name} ${i.find || ''}`.toLowerCase().includes(typed));
  if (now.top && !typed) found.unshift(now.top);
  at = Math.max(0, found.findIndex((i) => (typed ? i.name.toLowerCase().startsWith(typed) : i.id === now.value)));
  list.innerHTML = found.map((i, k) => `<button id="pick${k}" role="option" tabindex="-1" data-pick="${esc(i.id)}" aria-selected="${i.id === now.value}">${esc(i.name)}${i.note ? `<small>${esc(i.note)}</small>` : ''}</button>`).join('') || '<div class="note">None by that name.</div>';
  mark();
}

function take(k) {
  if (!found[k]) return;
  box.hidePopover();
  now.chosen(found[k].id);
}

input.oninput = fill;
list.onclick = (e) => { const b = e.target.closest('button'); if (b) take(Number(b.id.slice(4))); };
// The page's own keys wait while it is open.
box.onkeydown = (e) => {
  e.stopPropagation();
  const step = { ArrowDown: 1, ArrowUp: -1 }[e.key];
  if (step && found.length) { e.preventDefault(); at = (at + step + found.length) % found.length; mark(); }
  if (e.key === 'Enter') { e.preventDefault(); take(at); }
};

// The button, saying `text`.
export const pickButton = (id, text, label) => `<button id="${id}" class="pick" aria-haspopup="listbox" title="${esc(label)}">${esc(text)}</button>`;

// The button called `id` picks one of `items` ({ id, name, note, find: other words to find it by }),
// told in order of name after `top`; `value` is the one picked now, and `chosen` is told the next.
export function wirePicker(id, { items, top, value, chosen }) {
  const button = $(id);
  if (!button) return;
  button.onpointerdown = () => { again = isOpen(id); };
  button.onclick = () => {
    const close = again || isOpen(id);
    again = false;
    if (close) { box.hidePopover(); return; }
    now = { id, items: [...items].sort((a, b) => a.name.localeCompare(b.name)), top, value, chosen };
    const r = button.getBoundingClientRect();
    const below = window.innerHeight - r.bottom - 16;
    const up = below < 260 && r.top > below;
    Object.assign(box.style, { left: `${r.left}px`, width: `${r.width}px`, maxHeight: `${Math.min(420, up ? r.top - 16 : below)}px`, top: up ? 'auto' : `${r.bottom + 4}px`, bottom: up ? `${window.innerHeight - r.top + 4}px` : 'auto' });
    input.value = '';
    input.placeholder = button.title;
    input.setAttribute('aria-label', button.title);
    box.showPopover();
    fill();
    input.focus();
  };
}
