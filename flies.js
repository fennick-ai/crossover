// SVG fly from a set of mutant gene ids
(function () {
  const BODY = { yellow: '#e2b93b', black: '#262320', ebony: '#3a2a22', grey: '#8d8478' };
  const EYE = { white: '#f4f1e8', vermilion: '#e0561f', purple: '#7b3a8c', claret: '#8a1f3a', red: '#b3201c' };
  window.flySVG = function (mut, size) {
    const m = new Set(mut);
    const body = m.has('y') ? BODY.yellow : m.has('b') ? BODY.black : m.has('e') ? BODY.ebony : BODY.grey;
    const eye = m.has('w') ? EYE.white : m.has('v') ? EYE.vermilion : m.has('pr') ? EYE.purple : m.has('ca') ? EYE.claret : EYE.red;
    let wl = 34, ww = 11, wc = '#cfe3ea', wrot = 22;
    if (m.has('vg')) { wl = 9; ww = 5; }
    else if (m.has('m')) { wl = 22; ww = 8; }
    const curved = m.has('c');
    const dark = body === BODY.black || body === BODY.ebony;
    const stripe = dark ? '#000' : '#3a342c';
    const rough = m.has('ru');
    let s = `<svg viewBox="0 0 60 70" width="${size || 40}" height="${(size || 40) * 70 / 60}" class="fly">`;
    // wings
    const wing = (sx) => curved
      ? `<path d="M${30 + sx * 6} 34 q${sx * 22} 4 ${sx * 20} ${wl - 4}" fill="none" stroke="#9fb9c3" stroke-width="${ww * 0.7}" stroke-linecap="round" opacity=".8"/>`
      : `<ellipse cx="${30 + sx * (10 + (34 - wl) / 8)}" cy="${34 + wl * 0.5}" rx="${ww / 2 + 1}" ry="${wl / 2}" transform="rotate(${-sx * wrot} ${30 + sx * 8} 34)" fill="${wc}" stroke="#8aa5af" stroke-width=".7" opacity=".85"/>`;
    s += wing(-1) + wing(1);
    // legs
    s += `<g stroke="#2b2620" stroke-width="1.1" fill="none"><path d="M24 26 l-9 -4 M36 26 l9 -4 M23 32 l-10 2 M37 32 l10 2 M24 38 l-9 7 M36 38 l9 7"/></g>`;
    // abdomen
    s += `<ellipse cx="30" cy="48" rx="9" ry="14" fill="${body}" stroke="#171310" stroke-width=".8"/>`;
    for (let i = 0; i < 4; i++) s += `<path d="M${22.5 + i * 0.4} ${41 + i * 4} q7.5 3 15 0" stroke="${stripe}" stroke-width="1.6" fill="none" opacity="${dark ? .55 : .9}"/>`;
    // thorax
    s += `<ellipse cx="30" cy="30" rx="9" ry="9" fill="${body}" stroke="#171310" stroke-width=".8"/>`;
    if (m.has('sp')) s += `<circle cx="30" cy="30" r="3.2" fill="#2d1a10"/>`;
    if (m.has('bx')) s += `<ellipse cx="30" cy="38" rx="9" ry="3.5" fill="${body}" stroke="#171310" stroke-width=".8"/><circle cx="24" cy="38" r="2" fill="#e8e0cc"/><circle cx="36" cy="38" r="2" fill="#e8e0cc"/>`;
    // bristles (forked = bent)
    const bristle = m.has('f') ? 'M22 24 q-3 -4 -1 -6 l2 2 M38 24 q3 -4 1 -6 l-2 2' : 'M22 24 l-4 -7 M38 24 l4 -7';
    s += `<path d="${bristle}" stroke="#171310" stroke-width="1.1" fill="none" stroke-linecap="round"/>`;
    if (m.has('h')) s += `<g stroke="#171310" stroke-width=".7">${[...Array(10)].map((_, i) => `<path d="M${24 + (i % 5) * 3} ${25 + (i > 4 ? 6 : 0)} l.6 -3"/>`).join('')}</g>`;
    // head
    s += `<ellipse cx="30" cy="16" rx="7.5" ry="6.5" fill="${body}" stroke="#171310" stroke-width=".8"/>`;
    s += `<ellipse cx="24" cy="15" rx="4.4" ry="5.2" fill="${eye}" stroke="#171310" stroke-width=".7"/><ellipse cx="36" cy="15" rx="4.4" ry="5.2" fill="${eye}" stroke="#171310" stroke-width=".7"/>`;
    if (rough) s += `<g fill="#171310" opacity=".5"><circle cx="23" cy="14" r=".7"/><circle cx="25" cy="16" r=".7"/><circle cx="35" cy="14" r=".7"/><circle cx="37" cy="16" r=".7"/></g>`;
    else s += `<ellipse cx="22.6" cy="13.4" rx="1.3" ry="1.8" fill="#fff" opacity=".35"/><ellipse cx="34.6" cy="13.4" rx="1.3" ry="1.8" fill="#fff" opacity=".35"/>`;
    s += m.has('ss') ? `<path d="M29 10 l-1 -3 M31 10 l1 -3" stroke="#171310" stroke-width=".9"/>` : `<path d="M29 10 l-3 -5 M31 10 l3 -5" stroke="#171310" stroke-width=".9"/><path d="M26 5 l-3 1 M34 5 l3 1" stroke="#171310" stroke-width=".6"/>`;
    return s + '</svg>';
  };
})();
