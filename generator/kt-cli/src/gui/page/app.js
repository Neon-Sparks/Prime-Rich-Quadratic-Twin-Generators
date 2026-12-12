// The window of kt. Plain JavaScript, no framework and no build step. Every action asks the program that served this
// page (kt gui, on this computer only); it runs kt itself and answers. The page never builds HTML from text: every
// node is made with the DOM, so no text from a file or a program can become markup.
'use strict';
(function () {
  var TOKEN = document.querySelector('meta[name="kt-token"]').getAttribute('content');
  var NUM = new Intl.NumberFormat('en-GB');
  var PRESETS = [1000, 5000, 10000, 50000, 100000, 200000];
  var COUNTS = { 1: 'single', 2: 'double', 3: 'triple', 4: 'quadruple' };

  function $(id) { return document.getElementById(id); }

  // ---------------------------------------------------------------- small helpers

  function el(tag, attrs) {
    var e = document.createElement(tag);
    Object.keys(attrs || {}).forEach(function (k) {
      var v = attrs[k];
      if (v === null || v === undefined || v === false) return;
      if (k === 'class') e.className = v;
      else if (k === 'text') e.textContent = v;
      else if (k.slice(0, 2) === 'on') e.addEventListener(k.slice(2), v);
      else e.setAttribute(k, v === true ? '' : v);
    });
    for (var i = 2; i < arguments.length; i++) {
      var c = arguments[i];
      if (c === null || c === undefined) continue;
      e.appendChild(typeof c === 'string' ? document.createTextNode(c) : c);
    }
    return e;
  }

  function clear(n) { while (n.firstChild) n.removeChild(n.firstChild); return n; }
  function num(x) { return NUM.format(x); }
  function plural(n, one, many) { return n === 1 ? one : many; }

  function fixed(x, d) { return x.toLocaleString('en-GB', { minimumFractionDigits: d, maximumFractionDigits: d }); }

  // "45 seconds", "37 minutes", "2.5 hours", "3 days", "4.1 years".
  function timeWords(s) {
    if (s === null || s === undefined || !isFinite(s)) return 'unknown';
    if (s < 60) { var a = Math.max(1, Math.round(s)); return a + ' ' + plural(a, 'second', 'seconds'); }
    if (s < 3600) { var m = Math.round(s / 60); return m + ' ' + plural(m, 'minute', 'minutes'); }
    if (s < 48 * 3600) { var h = s / 3600; return (h < 10 ? fixed(h, 1) : num(Math.round(h))) + ' hours'; }
    var days = s / 86400;
    if (days < 365.25) return (days < 10 ? fixed(days, 1) : num(Math.round(days))) + ' days';
    var y = days / 365.25;
    return (y < 10 ? fixed(y, 1) : num(Math.round(y))) + ' years';
  }

  function minutesWords(m) {
    if (m % 1440 === 0) { var d = m / 1440; return d + ' ' + plural(d, 'day', 'days'); }
    if (m % 60 === 0) { var h = m / 60; return h + ' ' + plural(h, 'hour', 'hours'); }
    return num(m) + ' ' + plural(m, 'minute', 'minutes');
  }

  // "2026-12-10" as "10 Dec 2026".
  function dateWords(d) {
    var t = Date.parse(d + 'T12:00:00Z');
    return isNaN(t) ? String(d) : new Date(t).toLocaleDateString('en-GB', { day: 'numeric', month: 'short', year: 'numeric' });
  }

  function percent(p) {
    if (p === null || p === undefined) return 'unknown';
    if (p < 0.01) return 'under 1%';
    if (p > 0.99) return 'over 99%';
    return Math.round(p * 100) + '%';
  }

  function rand(n) { var a = new Uint32Array(1); window.crypto.getRandomValues(a); return a[0] % n; }
  function hex4() { return ('000' + rand(65536).toString(16)).slice(-4); }

  // An expression with its powers raised: after a "^" the exponent is a bracketed group (the outer brackets dropped,
  // brackets inside kept) or a run of letters and digits, and it is itself drawn the same way, so "b^(2^n)" gives b
  // with a raised 2 that has a raised n. "K·2^(m+1) − 1" gives K·2, a raised "m+1", and " − 1".
  function eqNode(text) {
    var span = el('span');
    var buf = '', i = 0;
    while (i < text.length) {
      var c = text.charAt(i);
      if (c !== '^' || i + 1 >= text.length) { buf += c; i++; continue; }
      var j = i + 1, exp;
      if (text.charAt(j) === '(') {
        var depth = 0, k = j;
        for (; k < text.length; k++) {
          if (text.charAt(k) === '(') depth++;
          else if (text.charAt(k) === ')') { depth--; if (depth === 0) break; }
        }
        exp = text.slice(j + 1, k);
        i = k + 1;
      } else {
        var m = /^[A-Za-z0-9]+/.exec(text.slice(j));
        if (!m) { buf += c; i++; continue; }
        exp = m[0];
        i = j + exp.length;
      }
      if (buf) span.appendChild(document.createTextNode(buf));
      buf = '';
      span.appendChild(el('sup', {}, eqNode(exp)));
    }
    if (buf) span.appendChild(document.createTextNode(buf));
    return span;
  }

  // A number as a program writes it, as people write it: "903674398635*2^33176-1" as "903674398635 · 2^33176 − 1",
  // "6^8-6^4+1" as "6^8 − 6^4 + 1". Signs inside an exponent's brackets are left as they are.
  function exprText(t) {
    var out = '', depth = 0, s = String(t).split('-/+').join('∓').split('+/-').join('±');
    for (var i = 0; i < s.length; i++) {
      var c = s.charAt(i), prev = s.charAt(i - 1), next = s.charAt(i + 1);
      if (c === '(') depth++;
      if (c === ')') depth--;
      if (c === '*') { out += ' · '; continue; }
      if (depth === 0 && (c === '-' || c === '+') && /[0-9)]/.test(prev) && /[0-9(]/.test(next)) { out += c === '-' ? ' − ' : ' + '; continue; }
      if (depth === 0 && (c === '∓' || c === '±')) { out += ' ' + c + ' '; continue; }
      out += c;
    }
    return out;
  }

  function announce(text) {
    var a = $('announce');
    a.textContent = '';
    setTimeout(function () { a.textContent = text; }, 60);
  }

  function debounce(fn, ms) {
    var t = null;
    return function () { clearTimeout(t); t = setTimeout(fn, ms); };
  }

  function copyText(text, doneId) {
    var done = function (msg) { $(doneId).textContent = msg; setTimeout(function () { $(doneId).textContent = ''; }, 4000); };
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(text).then(function () { done('Copied.'); }, function () { done('Could not copy; select the text and copy it.'); });
    } else {
      done('Could not copy; select the text and copy it.');
    }
  }

  // ---------------------------------------------------------------- talking to kt gui

  var offline = false;
  function setOffline(v) {
    if (v === offline) return;
    offline = v;
    $('offline').hidden = !v;
  }

  async function api(path, body) {
    var opt = { method: body === undefined ? 'GET' : 'POST', headers: { 'X-KT-Token': TOKEN }, cache: 'no-store', credentials: 'same-origin' };
    if (body !== undefined) { opt.headers['Content-Type'] = 'application/json'; opt.body = JSON.stringify(body); }
    var r;
    try {
      r = await fetch(path, opt);
    } catch (e) {
      setOffline(true);
      throw { code: 'offline', message: String(e) };
    }
    setOffline(false);
    var data = {};
    try { data = await r.json(); } catch (e) { data = {}; }
    if (!r.ok) {
      var err = data && data.error ? data.error : { code: 'other', message: 'answer ' + r.status };
      throw err;
    }
    return data;
  }

  // The plain words for an error of kt (the codes of docs/PROGRESS_JSON.md and of the window's server).
  function errorWords(e) {
    var m = (e && e.message) || '';
    switch (e && e.code) {
      case 'offline': return 'kt is not running. Hunts keep running; open kt again to see them.';
      case 'disk_full': return 'The disk with the results folder is full. The hunt has stopped and saved what it could. Free some space, then press Continue.';
      case 'no_card': return 'No graphics card found. Choose Automatic or the processor as the device.';
      case 'card_check_failed': return 'The graphics card failed its check, so kt will not use it. Choose Automatic or the processor as the device.';
      case 'settings_differ': return 'This name is already used by a hunt with other settings. Choose another name.';
      case 'needs_card': return 'This hunt was started on the graphics card at a size the processor cannot take. Continue it on a PC with a card.';
      case 'needs_vector_width': return 'This hunt needs a processor with wider vector arithmetic (AVX2 or AVX-512) than this one. Continue it on the PC where it was started.';
      default: return m || 'Something went wrong.';
    }
  }

  // A copper box with the words and, folded, the program's own message.
  function errorBox(e) {
    var box = el('div', { class: 'note', role: 'alert' }, el('p', {}, el('b', { text: errorWords(e) })));
    if (e && e.message && e.message !== errorWords(e)) {
      box.appendChild(el('details', {}, el('summary', { text: 'Details' }), el('p', { class: 'small path', text: e.message })));
    }
    return box;
  }

  // ---------------------------------------------------------------- screens

  var SCREENS = ['welcome', 'start', 'running', 'hunts', 'tools', 'settings', 'help', 'find'];
  var TABS = ['start', 'running', 'hunts', 'tools', 'settings', 'help'];
  var current = 'start', previous = 'start';

  function go(id, focus) {
    if (id !== current) previous = current;
    current = id;
    SCREENS.forEach(function (s) { $(s).classList.toggle('on', s === id); });
    document.querySelectorAll('nav button').forEach(function (b) {
      if (b.getAttribute('data-go') === id) b.setAttribute('aria-current', 'page'); else b.removeAttribute('aria-current');
    });
    window.scrollTo(0, 0);
    if (focus !== false) {
      // The first heading that is shown (Running has one for "no hunt" and one for a hunt).
      var heads = $(id).querySelectorAll('h1');
      for (var i = 0; i < heads.length; i++) { if (heads[i].offsetParent !== null) { heads[i].focus(); break; } }
    }
    if (id === 'hunts') { if (subShown === 'finds') loadAllFinds(); else loadHunts(); }
    if (id === 'settings') loadSettings();
    if (id === 'tools') renderTools();
  }

  document.querySelectorAll('nav button').forEach(function (b) {
    b.addEventListener('click', function () { go(b.getAttribute('data-go')); });
  });
  document.addEventListener('keydown', function (e) {
    if (e.altKey && !e.ctrlKey && !e.metaKey && e.key >= '1' && e.key <= '6') {
      e.preventDefault();
      go(TABS[Number(e.key) - 1]);
    }
    if (e.key === 'Escape') {
      var open = document.querySelector('details[open]');
      if (open && open.contains(document.activeElement)) { open.removeAttribute('open'); open.querySelector('summary').focus(); }
    }
  });

  // ---------------------------------------------------------------- state

  var S = {
    kinds: [], devices: null, count: 2, kind: 'twin', digits: 10000, other: false,
    tagEdited: false, suffix: hex4(), results: '',
    watch: null, lastEst: null,
  };

  function kindOf(name) { for (var i = 0; i < S.kinds.length; i++) if (S.kinds[i].name === name) return S.kinds[i]; return null; }
  function plainName(name) { var k = kindOf(name); return k ? k.plain_name : name; }
  function firstSign(k) { return k && k.members && k.members[0] ? k.members[0].sign : '-1'; }
  function cardLimits(k) { return k && k.devices.indexOf('gpu') >= 0 ? k.limits.gpu : null; }

  // ---------------------------------------------------------------- New hunt: kinds and size

  function renderCounts() {
    document.querySelectorAll('[data-count]').forEach(function (b) {
      b.setAttribute('aria-pressed', String(Number(b.getAttribute('data-count')) === S.count));
    });
  }

  // What the letters of a family's equations mean, and where its tests run: why a form runs on the processor only
  // (cpu), or what the graphics card does for it (gpu).
  var FAMILY = {
    power2: { letters: 'K and m are whole numbers the program chooses. K is odd; 2^m means 2 multiplied by itself m times.',
              cpu: 'Why only the processor? The graphics card part of kt tests numbers of the form K·2^m − 1; this form starts with K·2^m + 1.' },
    base: { letters: 'b is the base, a whole number the program chooses; n is the level. b^(2^n) means b multiplied by itself 2^n times.',
            gpu: 'On the graphics card: the Fermat tests of each number, for n from 11 to 23 and b up to a limit proved for each n (every b of the kind, up to 2,147,483,647, at every n); every proof, and any b the card does not take, on the processor. Give n and a range of b to use the card.' },
    sparse: { letters: 'k, m and p are whole numbers the program chooses, p a prime. 3^p means 3 multiplied by itself p times; i is the square root of −1 and ω a complex cube root of 1.',
              gpu: 'On the graphics card: the power of each test, checked as it runs; the base of each test, every prime\'s certificate and its check with GMP on the processor. A number the card does not take is tested on the processor. Automatic measures the processor and the graphics card for the hunt and takes the faster, preferring the card when they are close.' },
    spiral: { letters: 'z = a + b·i is a point of the square grid (i is the square root of −1), or z = a + b·ω of the triangular grid (ω is a cube root of 1 other than 1); a and b are whole numbers the program chooses. z^L means z multiplied by itself L times; |x|² is the square of the size of x, and Norm is the same for the triangular grid. Each probable prime is proved with an elliptic curve, a proof that costs about forty tests of the same size in short trials; not yet measured in a recorded test.',
              gpu: 'On the graphics card: the probable-prime test of each number, checked as it runs; each probable prime is confirmed with GMP and proved with an elliptic curve on the processor. A number the card does not take is tested on the processor. Automatic measures the processor and the graphics card for the hunt and takes the faster, preferring the card when they are close.' },
  };
  function familyOf(k) { return k && k.group ? k.group : 'power2'; }

  // How a form's finds are proved, from its members' proofs: each test named once.
  function proofLine(k) {
    var seen = [];
    (k.members || []).forEach(function (m) { if (seen.indexOf(m.proof) < 0) seen.push(m.proof); });
    return seen.length ? seen.join(' and ') : k.proof;
  }

  function renderKinds() {
    var box = clear($('kinds'));
    var list = S.kinds.filter(function (k) { return k.count === S.count; });
    if (list.length === 0) { box.appendChild(el('p', { class: 'muted', text: 'No form of this count is built yet.' })); clear($('kinds-note')); return; }
    if (!list.some(function (k) { return k.name === S.kind; })) S.kind = list[0].name;
    var groups = [];
    list.forEach(function (k) { if (groups.indexOf(familyOf(k)) < 0) groups.push(familyOf(k)); });
    groups.forEach(function (g) {
      var of = list.filter(function (k) { return familyOf(k) === g; });
      if (groups.length > 1) box.appendChild(el('h3', { class: 'kgroup', text: of[0].group_name || g }));
      of.forEach(function (k) {
        var gpu = k.devices.indexOf('gpu') >= 0;
        var input = el('input', { type: 'radio', name: 'kind', value: k.name });
        input.checked = k.name === S.kind;
        input.addEventListener('change', function () { if (input.checked) { S.kind = k.name; kindChanged(); } });
        var label = el('label', { class: 'kind' + (input.checked ? ' sel' : '') },
          input,
          el('span', { class: 'name', text: k.plain_name }),
          el('div', { class: 'eq', title: FAMILY[g].letters }, eqNode(k.equation)),
          el('div', { class: 'small' }, eqNode(k.line)),
          el('div', { class: 'tags' },
            el('span', { class: 'tag' }, eqNode('Proved by ' + proofLine(k))),
            gpu ? el('span', { class: 'tag', title: FAMILY[g].gpu || '', text: g === 'base' ? 'Runs on the processor and the graphics card (n from 11 to 23)' : 'Runs on the processor and the graphics card' })
                : el('span', { class: 'tag cpu', title: FAMILY[g].cpu, text: 'Runs on the processor only' })));
        box.appendChild(label);
      });
    });
    var note = [];
    groups.forEach(function (g) { note.push(FAMILY[g].letters); });
    clear($('kinds-note')).appendChild(eqNode(note.join(' ')));
  }

  // The size fields of the kind's family under More settings: n and a range of b; m and a range of k (roof); a range
  // of p (gm-norm, em-norm); bits of K and exact digits for the forms K·2^m ± 1 only.
  function sizeFieldsShown() {
    var k = kindOf(S.kind), g = familyOf(k);
    var perPrime = !!(k && k.param === 'p');
    $('opt-n').hidden = g !== 'base'; $('opt-b').hidden = g !== 'base';
    $('opt-m').hidden = !(g === 'sparse' && !perPrime); $('opt-k').hidden = !(g === 'sparse' && !perPrime);
    $('opt-p').hidden = !(g === 'sparse' && perPrime);
    ['opt-l', 'opt-zb', 'opt-a'].forEach(function (id) { $(id).hidden = g !== 'spiral'; });
    $('opt-j').hidden = !(g === 'spiral' && k && k.has_j);
    $('opt-kbits').hidden = g !== 'power2'; $('opt-exact').hidden = g !== 'power2';
  }

  function fieldNumber(id) { var v = $(id).value.trim(); return v === '' ? null : Number(v); }

  // The size fields of the form, for the kind's family only (the others are sent empty).
  function sizeJson() {
    var r = { n: null, b_lo: null, b_hi: null, m: null, k_lo: null, k_hi: null, p_lo: null, p_hi: null, l: null, zb: null, j: null, a_lo: null, a_hi: null };
    var g = familyOf(kindOf(S.kind));
    if (g === 'base') { r.n = fieldNumber('size-n'); r.b_lo = fieldNumber('size-b-lo'); r.b_hi = fieldNumber('size-b-hi'); }
    if (g === 'sparse' && !$('opt-m').hidden) { r.m = fieldNumber('size-m'); r.k_lo = fieldNumber('size-k-lo'); r.k_hi = fieldNumber('size-k-hi'); }
    if (g === 'sparse' && !$('opt-p').hidden) { r.p_lo = fieldNumber('size-p-lo'); r.p_hi = fieldNumber('size-p-hi'); }
    if (g === 'spiral') {
      r.l = fieldNumber('size-l'); r.zb = fieldNumber('size-zb'); r.a_lo = fieldNumber('size-a-lo'); r.a_hi = fieldNumber('size-a-hi');
      if (!$('opt-j').hidden) r.j = fieldNumber('size-j');
    }
    return r;
  }

  // A range given sets the size: the digits are then not used, and the page says so.
  function rangeGiven() {
    var r = sizeJson();
    var which = r.b_lo !== null && r.b_hi !== null ? 'b' : r.k_lo !== null && r.k_hi !== null ? 'k' : r.p_lo !== null && r.p_hi !== null ? 'p'
      : r.a_lo !== null && r.a_hi !== null ? 'a' : null;
    var note = $('size-by-range');
    note.textContent = which ? 'The range of ' + which + ' under More settings sets the size of this hunt, so the digits are not used.' : '';
    note.hidden = !which;
    return which;
  }

  function kindChanged() {
    document.querySelectorAll('#kinds .kind').forEach(function (l) { l.classList.toggle('sel', l.querySelector('input').checked); });
    sizeFieldsShown();
    renderLimits();
    renderDevices();
    formChanged();
  }

  function renderPresets() {
    var box = clear($('presets'));
    PRESETS.forEach(function (d) {
      box.appendChild(el('button', { type: 'button', 'aria-pressed': String(!S.other && S.digits === d), text: num(d), onclick: function () {
        S.other = false; S.digits = d; $('other-row').hidden = true; renderPresets(); sizeChanged();
      } }));
    });
    box.appendChild(el('button', { type: 'button', 'aria-pressed': String(S.other), text: 'Other…', onclick: function () {
      S.other = true; $('other-row').hidden = false; $('digits-other').value = String(S.digits); renderPresets(); $('digits-other').focus();
    } }));
  }

  function sizeChanged() { renderLimits(); renderDevices(); formChanged(); }

  function renderLimits() {
    var k = kindOf(S.kind), g = cardLimits(k);
    var proc = 'Processor: any size; above about 20,000 digits the processor is slow.';
    var card = !g ? '' : g.n_min !== undefined
      ? 'Graphics card: the numbers of each b, for n from ' + g.n_min + ' to ' + g.n_max + ' and b up to ' + (g.b_max[String(g.n_min)] === g.b_max[String(g.n_max)] ? num(g.b_max[String(g.n_min)]) + ' at every n' : num(g.b_max[String(g.n_min)]) + ' at n = ' + g.n_min + ' down to ' + num(g.b_max[String(g.n_max)]) + ' at n = ' + g.n_max) + '. '
      : 'Graphics card: ' + num(g.digits_min) + ' to about ' + num(g.digits_max) + ' digits. ';
    $('limits').textContent = card + proc;
  }

  // ---------------------------------------------------------------- devices

  // Why a card cannot run this hunt, or null.
  // For the New hunt form, or for the hunt `kind` of `digits` being continued.
  function cardRefusal(kind, digits) {
    var k = kindOf(kind || S.kind), g = cardLimits(k);
    var d = digits || S.digits;
    if (!g) {
      var fam = familyOf(k);
      if (fam === 'base') return 'this form starts with b^(2^n) − b^(2^(n−1)) − 1, which the graphics card does not test';
      return 'this form starts with K·2^m + 1, which the graphics card does not test';
    }
    if (g.n_min !== undefined) {
      // A form of a base b: the card takes n from n_min to n_max and b up to b_max[n]; the hunt checks the range.
      var n = fieldNumber('size-n');
      if (n === null) return 'give the level n (from ' + g.n_min + ' to ' + g.n_max + ') and a range of b to use the graphics card';
      if (n < g.n_min || n > g.n_max) return 'the graphics card takes n from ' + g.n_min + ' to ' + g.n_max;
      var lo = fieldNumber('size-b-lo');
      if (lo !== null && lo > g.b_max[String(n)]) return 'at n = ' + n + ' the graphics card takes b up to ' + num(g.b_max[String(n)]);
      return null;
    }
    if (d < g.digits_min) return 'the graphics card takes ' + num(g.digits_min) + ' digits and more';
    if (d > g.digits_max) return 'the graphics card takes up to about ' + num(g.digits_max) + ' digits';
    return null;
  }

  function deviceOptions(select, keep, kind, digits) {
    var old = keep ? select.value : 'auto';
    clear(select);
    select.appendChild(el('option', { value: 'auto', text: 'Automatic (recommended)' }));
    var d = S.devices;
    var threads = d ? d.processor.threads : null;
    select.appendChild(el('option', { value: 'cpu', text: 'Processor' + (threads ? ', ' + threads + ' threads' : '') }));
    var why = cardRefusal(kind, digits);
    (d ? d.cards : []).forEach(function (c) {
      var o = el('option', { value: 'gpu:' + c.index, text: why ? 'Not for this hunt: ' + c.name + ' (' + why + ')' : 'Graphics card: ' + c.name + ', ' + num(c.memory_mb) + ' MB' });
      if (why) o.disabled = true;
      select.appendChild(o);
    });
    var found = Array.prototype.some.call(select.options, function (o) { return o.value === old && !o.disabled; });
    select.value = found ? old : 'auto';
  }

  function renderDevices() {
    deviceOptions($('device'), true);
    var note = $('device-note');
    if (S.devices && S.devices.cards.length === 0) {
      note.textContent = 'No graphics card found. kt will use the processor. That is fine.';
      note.hidden = false;
    } else if (S.devices && cardRefusal()) {
      note.textContent = 'Here the hunt runs on the processor: ' + cardRefusal() + '.';
      note.hidden = false;
    } else {
      note.hidden = true;
    }
  }

  function deviceValue(select) {
    var v = select.value || 'auto';
    if (v.indexOf('gpu:') === 0) return { device: 'gpu', card: Number(v.slice(4)) };
    return { device: v, card: 0 };
  }

  function threadOptions(select) {
    clear(select);
    var n = S.devices ? S.devices.processor.threads : 0;
    select.appendChild(el('option', { value: 'all', text: n ? 'All (' + n + ')' : 'All' }));
    for (var t = n - 1; t >= 1; t--) select.appendChild(el('option', { value: String(t), text: String(t) }));
  }

  $('check-device').addEventListener('click', async function () {
    var out = clear($('check-result'));
    var dv = deviceValue($('device'));
    var card = dv.device === 'gpu' ? dv.card : (S.devices && S.devices.cards.length ? 0 : null);
    if (card === null) {
      out.appendChild(el('p', { class: 'small', text: 'The processor has no separate self-test yet. Every test of a hunt carries its own error check.' }));
      return;
    }
    var btn = $('check-device');
    btn.disabled = true;
    out.appendChild(el('p', { class: 'small', text: 'Checking…' }));
    try {
      var r = await api('/api/selftest', { card: card });
      clear(out);
      if (r.passed) out.appendChild(el('p', { class: 'small ok', text: 'Passed: this device calculates correctly.' }));
      else { out.appendChild(el('p', { class: 'small', text: 'Failed: see below.' })); out.appendChild(errorBox(r.error || {})); }
    } catch (e) {
      clear(out).appendChild(errorBox(e));
    }
    btn.disabled = false;
  });

  // ---------------------------------------------------------------- stop rules

  function stopRules(timeBox, amount, unit, findsBox, count) {
    return {
      stop_minutes: $(timeBox).checked ? Number($(amount).value) * Number($(unit).value) : null,
      stop_finds: $(findsBox).checked ? Number($(count).value) : null,
    };
  }

  function stopSummary(r) {
    if (r.stop_minutes && r.stop_finds) return 'Stops after ' + minutesWords(r.stop_minutes) + ' or ' + r.stop_finds + ' ' + plural(r.stop_finds, 'find', 'finds') + ', whichever comes first.';
    if (r.stop_minutes) return 'Stops after ' + minutesWords(r.stop_minutes) + '.';
    if (r.stop_finds) return 'Stops after ' + r.stop_finds + ' ' + plural(r.stop_finds, 'find', 'finds') + '.';
    return 'Runs until you stop it.';
  }

  // ---------------------------------------------------------------- the form, its command and its estimate

  function threadsValue(select) { return select.value === 'all' || !select.value ? null : Number(select.value); }

  function formJson() {
    var dv = deviceValue($('device'));
    var r = stopRules('stop-time', 'stop-amount', 'stop-unit', 'stop-finds', 'stop-count');
    var seed = $('seed').value.trim();
    var kb = $('kbits').value.trim();
    var f = {
      kind: S.kind, digits: S.digits, device: dv.device, card: dv.card,
      stop_minutes: r.stop_minutes, stop_finds: r.stop_finds,
      tag: $('tag').value.trim(),
      seed: seed === '' ? 0 : Number(seed), k_bits: kb === '' ? 40 : Number(kb),
      exact_digits: $('exact').checked, threads: threadsValue($('threads')),
      low_priority: $('low-priority').checked,
    };
    var size = sizeJson();
    Object.keys(size).forEach(function (key) { f[key] = size[key]; });
    return f;
  }

  function autoTag() {
    if (!S.tagEdited) $('tag').value = S.kind + '-' + S.digits + '-' + S.suffix;
  }

  function showFieldErrors(errors) {
    var byField = {};
    (errors || []).forEach(function (e) { byField[e.field] = e.message; });
    // A field's error under it; the two ends of a range share one line.
    [['tag', 'err-tag'], ['digits', 'err-digits'], ['device', 'err-device'], ['n', 'err-n'], ['m', 'err-m'],
     ['b_lo b_hi', 'err-b'], ['k_lo k_hi', 'err-k'], ['p_lo p_hi', 'err-p'], ['l', 'err-l'], ['zb', 'err-zb'], ['j', 'err-j'],
     ['a_lo a_hi', 'err-a']].forEach(function (p) {
      var box = $(p[1]);
      var msg = p[0].split(' ').map(function (f) { return byField[f]; }).filter(Boolean)[0] || '';
      box.textContent = msg;
      box.hidden = !msg;
    });
    [['size-n', 'n'], ['size-m', 'm'], ['size-b-lo', 'b_lo'], ['size-b-hi', 'b_hi'], ['size-k-lo', 'k_lo'], ['size-k-hi', 'k_hi'],
     ['size-p-lo', 'p_lo'], ['size-p-hi', 'p_hi'], ['size-l', 'l'], ['size-zb', 'zb'], ['size-j', 'j'], ['size-a-lo', 'a_lo'],
     ['size-a-hi', 'a_hi']].forEach(function (p) { $(p[0]).setAttribute('aria-invalid', byField[p[1]] ? 'true' : 'false'); });
    $('tag').setAttribute('aria-invalid', byField.tag ? 'true' : 'false');
    return byField;
  }

  var planSeq = 0;
  async function refreshPlan() {
    var seq = ++planSeq;
    try {
      var p = await api('/api/plan', formJson());
      if (seq !== planSeq) return;
      $('cmd').textContent = p.command || '';
      $('cmd-low').hidden = !$('low-priority').checked;
      showFieldErrors(p.errors);
    } catch (e) { /* the connection bar says it */ }
  }

  var estSeq = 0;
  function estimateAsk(measure) {
    var f = formJson();
    var ask = { kind: f.kind, digits: f.digits, device: f.device, card: f.card, stop_minutes: f.stop_minutes, stop_finds: f.stop_finds,
                exact_digits: f.exact_digits, k_bits: f.k_bits, measure: !!measure };
    var size = sizeJson();
    Object.keys(size).forEach(function (key) { ask[key] = size[key]; });
    return ask;
  }

  function renderEstimate(r, ask) {
    var box = clear($('est-body'));
    var note = $('size-note');
    note.hidden = true;
    if (!r || r.basis === 'none' || !r.estimate) {
      box.appendChild(el('dl', {},
        el('dt', { text: 'Expected time per find on this PC' }),
        el('dd', { text: 'Not measured on this PC yet.' })));
      box.appendChild(el('button', { type: 'button', class: 'btn out sm', text: 'Measure now (about 30 seconds)', onclick: function () { measure(); } }));
      return;
    }
    var e = r.estimate;
    if (e.estimated === false) {
      // The spiral kinds: no checked heuristic of how often they are prime, so no time per find is given.
      box.appendChild(el('dl', {},
        el('dt', { text: 'Expected time per find on this PC' }),
        el('dd', { text: 'Not estimated: ' + e.reason + '.' }),
        el('dt', { text: 'The hunt would search' }),
        el('dd', { class: 'small', text: e.window }),
        el('dt', { text: 'The proof' }),
        el('dd', { class: 'small', text: 'Each probable prime is proved with an elliptic curve; ' + e.proof_cost + '.' })));
      return;
    }
    // The predicted sieve depth, for the Running screen's "Stage i of about n".
    S.lastEst = { kind: ask.kind, digits: ask.digits, depth: e.depth };
    var dl = el('dl');
    dl.appendChild(el('dt', { text: 'Expected time per find on this PC' }));
    dl.appendChild(el('dd', {}, el('span', { class: 'big', text: 'about ' + timeWords(e.seconds_per_find) })));
    var n = ask.stop_finds || 1;
    var findsWord = n + ' ' + plural(n, 'find', 'finds');
    if (e.chance && !Array.isArray(e.chance)) {
      dl.appendChild(el('dt', { text: 'Chance of at least ' + findsWord + ' in ' + minutesWords(ask.stop_minutes) }));
      dl.appendChild(el('dd', {}, el('span', { class: 'big', text: 'about ' + percent(e.chance.probability) })));
    } else if (Array.isArray(e.chance)) {
      dl.appendChild(el('dt', { text: n === 1 ? 'Chance of a find' : 'Chance of at least ' + findsWord }));
      dl.appendChild(el('dd', { text: 'in 1 day: ' + percent(e.chance[0].probability) + ' · 1 week: ' + percent(e.chance[1].probability) + ' · 1 month: ' + percent(e.chance[2].probability) }));
    }
    var dev = e.device === 'gpu' ? 'graphics card' : 'processor';
    dl.appendChild(el('dt', { text: 'Based on' }));
    var basis;
    if (r.basis === 'part') basis = 'Estimated on this PC from part of a test (' + dev + '): a whole test did not fit in the short trial. Not kept as a measured speed.';
    else if (r.basis === 'scaled') basis ='Estimated from a measurement at ' + num(r.basis_digits) + ' digits on this PC (' + dev + ').';
    else basis = 'Measured on this PC on ' + dateWords(r.basis_date) + ' (' + dev + ', ' + (r.basis_digits ? num(r.basis_digits) + ' digits' : 'this range') + ').';
    dl.appendChild(el('dd', { class: 'small', text: basis }));
    if (e.device_choice && e.device_choice.why) {
      dl.appendChild(el('dt', { text: 'Why the ' + dev }));
      dl.appendChild(el('dd', { class: 'small', text: 'Automatic: ' + e.device_choice.why + '.' }));
    }
    box.appendChild(dl);
    box.appendChild(el('button', { type: 'button', class: 'btn out sm', text: 'Measure again (about 30 seconds)', onclick: function () { measure(); } }));
    var year = 365.25 * 86400;
    if (e.seconds_per_find > year) {
      note.textContent = 'At this size one find is expected only after about ' + fixed(e.seconds_per_find / year, 1) + ' years on this PC. Smaller sizes give finds much sooner.';
      note.hidden = false;
    }
  }

  async function refreshEstimate() {
    var seq = ++estSeq;
    var ask = estimateAsk(false);
    if (!kindOf(ask.kind) || !(ask.digits >= 2)) return;
    try {
      var r = await api('/api/estimate', ask);
      if (seq === estSeq) renderEstimate(r, ask);
    } catch (e) {
      if (seq === estSeq) notEstimated(e);
    }
  }

  // The engine could not estimate this hunt (a size it cannot plan, a field to correct): the panel says so plainly.
  function notEstimated(e) {
    var box = clear($('est-body'));
    box.appendChild(el('dl', {},
      el('dt', { text: 'Expected time per find on this PC' }),
      el('dd', { text: 'Not estimated: ' + (e && e.message ? e.message : errorWords(e)) })));
  }

  async function measure() {
    var seq = ++estSeq;
    var ask = estimateAsk(true);
    var box = clear($('est-body'));
    box.appendChild(el('p', { text: 'Measuring the speed of this PC…' }));
    announce('Measuring the speed of this PC…');
    $('measure-btn').disabled = true;
    try {
      var r = await api('/api/estimate', ask);
      if (seq === estSeq) {
        renderEstimate(r, ask);
        announce('Measured. Expected time per find: about ' + timeWords(r.estimate && r.estimate.seconds_per_find) + '.');
        // Measured first: the hunt can be started from here with the form as it is.
        if (r && r.estimate) {
          $('est-body').appendChild(el('button', { type: 'button', class: 'btn sm', text: 'Start this hunt', onclick: function () { $('hunt-form').requestSubmit(); } }));
        }
      }
    } catch (e) {
      if (seq === estSeq) notEstimated(e);
    }
    $('measure-btn').disabled = false;
  }

  var planSoon = debounce(refreshPlan, 150);
  var estimateSoon = debounce(refreshEstimate, 500);

  function formChanged() {
    rangeGiven();
    autoTag();
    $('stop-summary').textContent = stopSummary(stopRules('stop-time', 'stop-amount', 'stop-unit', 'stop-finds', 'stop-count'));
    planSoon();
    estimateSoon();
  }

  document.querySelectorAll('[data-count]').forEach(function (b) {
    b.addEventListener('click', function () {
      S.count = Number(b.getAttribute('data-count'));
      renderCounts();
      renderKinds();
      kindChanged();
    });
  });
  $('digits-other').addEventListener('input', function () {
    var v = Number($('digits-other').value);
    if (v >= 2 && Math.floor(v) === v) { S.digits = v; sizeChanged(); }
  });
  ['device', 'stop-time', 'stop-amount', 'stop-unit', 'stop-finds', 'stop-count', 'seed', 'kbits', 'exact', 'threads', 'low-priority',
   'size-n', 'size-b-lo', 'size-b-hi', 'size-m', 'size-k-lo', 'size-k-hi', 'size-p-lo', 'size-p-hi'].forEach(function (id) {
    $(id).addEventListener('input', formChanged);
    $(id).addEventListener('change', formChanged);
  });
  // The card's choice for a form of a base b depends on n and b.
  ['size-n', 'size-b-lo'].forEach(function (id) { $(id).addEventListener('change', renderDevices); });
  $('tag').addEventListener('input', function () { S.tagEdited = $('tag').value.trim() !== ''; planSoon(); });
  $('results').addEventListener('change', async function () {
    try { await api('/api/results', { path: $('results').value }); formChanged(); } catch (e) { /* shown by the bar */ }
  });
  $('open-folder').addEventListener('click', function () { api('/api/open-folder', {}).catch(function () {}); });
  $('copy-cmd').addEventListener('click', function () { copyText($('cmd').textContent, 'copy-cmd-done'); });
  $('measure-btn').addEventListener('click', function () { measure(); });

  $('hunt-form').addEventListener('submit', async function (ev) {
    ev.preventDefault();
    var out = clear($('start-error'));
    var f = formJson();
    $('start-btn').disabled = true;
    try {
      var r = await api('/api/hunt/start', f);
      S.suffix = hex4();
      S.tagEdited = false;
      $('seed').value = String(rand(1000000));
      formChanged();
      watch(r.tag, r.offset, f.stop_minutes, null, f.low_priority);
      go('running');
    } catch (e) {
      out.appendChild(errorBox(e));
      showFieldErrors(e.code === 'name_used' ? [{ field: 'tag', message: e.message }] : []);
    }
    $('start-btn').disabled = false;
  });

  // ---------------------------------------------------------------- Running

  var STAGES = ['starting', 'measuring', 'sieving', 'testing', 'proving'];

  function newRun(tag) {
    return { tag: tag, stage: 0, kind: null, digits: null, device: null, why: null, pid: null, minutes: null, startMs: null,
             sieve: null, sieveDone: null, p: null, finds: [], failed: null, stopping: false, ended: null, seenFinds: 0, depthSetting: null };
  }

  // Follows a hunt from byte `from` of its events file (null: from the start of its last session). `info` gives the
  // kind and size of a hunt started elsewhere, whose events this window does not have.
  function watch(tag, from, minutes, info, low) {
    // A hunt shown from its history (no offset) announces only what happens from now on.
    var history = from === undefined || from === null;
    var lowNow = low === undefined || low === null ? !!(S.settings && S.settings.low_priority) : !!low;
    S.watch = { tag: tag, from: history ? null : from, R: newRun(tag), busy: false, quiet: history, low: lowNow, pausing: false };
    if (minutes) S.watch.R.minutes = minutes;
    if (info) { S.watch.R.kind = info.kind; S.watch.R.digits = info.digits; }
    $('run-empty').hidden = true;
    $('run-view').hidden = false;
    clear($('run-alert')).removeAttribute('data-for');
    $('find-notice').hidden = true;
    $('find-notice').removeAttribute('data-for');
    renderRun();
    pollHunt();
  }

  function applyEvent(R, e) {
    switch (e.event) {
      case 'started':
        var keep = R.minutes;
        Object.assign(R, newRun(R.tag));
        R.kind = e.kind; R.digits = e.settings ? e.settings.digits : null; R.pid = e.pid;
        R.depthSetting = e.settings ? e.settings.depth : null;
        R.minutes = (e.settings && e.settings.minutes) || keep || null;
        R.startMs = Date.parse(e.time);
        break;
      case 'device':
        R.stage = Math.max(R.stage, 1);
        R.device = e.device === 'gpu' ? 'graphics card: ' + (e.name || '') : 'processor, ' + e.threads + ' threads';
        R.why = e.why;
        break;
      case 'trial': R.stage = Math.max(R.stage, 1); break;
      case 'resumed': R.sieveDone = { depth: e.depth, survivors: e.survivors, etpf: e.expected_tests_per_find }; break;
      case 'sieve': R.stage = 2; R.sieve = e; break;
      case 'sieve_done': R.sieveDone = { depth: e.depth, survivors: e.survivors, etpf: e.expected_tests_per_find }; break;
      case 'progress': R.stage = 3; R.p = e; break;
      case 'proving': R.stage = 4; break;
      case 'find': R.stage = 3; R.finds.push(e); break;
      case 'check_failed': R.failed = e; announce('A check found a calculation error. No result is affected.'); break;
      case 'stopping': R.stopping = true; break;
      case 'stopped': R.ended = { type: 'stopped', code: e.code, reason: e.reason, finds: e.finds }; break;
      case 'error': R.ended = { type: 'error', code: e.code, message: e.message }; break;
    }
  }

  function stoppedWords(end, paused) {
    if (paused && end.code === 'interrupted') return 'Paused: the hunt saved and stopped. Resume continues it with the same settings.';
    switch (end.code) {
      case 'interrupted': return 'Stopped and saved. You can continue it from Hunts and finds.';
      case 'target_reached': return 'Finished: ' + num(end.finds) + ' ' + plural(end.finds, 'find', 'finds') + ', as asked.';
      case 'range_used_up': case 'no_next_window': return 'The range is used up: every candidate was tested. Start a new range with the same settings from Hunts and finds.';
      case 'time_cap': return 'Stopped after the time you set, and saved. You can continue it from Hunts and finds.';
      case 'test_cap': return 'Stopped after the number of tests you set, and saved.';
      default: return 'Stopped: ' + (end.reason || end.code) + '.';
    }
  }

  async function pollHunt() {
    var w = S.watch;
    if (!w || w.busy) return;
    w.busy = true;
    try { await pollOnce(w); } finally { w.busy = false; }
  }

  async function pollOnce(w) {
    var q = '/api/hunt?tag=' + encodeURIComponent(w.tag) + (w.from === null ? '' : '&from=' + w.from) + ($('run-details-fold').open ? '&log=1' : '');
    var v;
    try { v = await api(q); } catch (e) { return; }
    if (S.watch !== w) return;
    var R = w.R;
    var wasEnded = !!R.ended;
    v.events.forEach(function (e) { applyEvent(R, e); });
    w.from = v.next;
    // A hunt started elsewhere (no events here): what its status file says.
    if (!R.p && v.status && v.status.progress) { R.p = v.status.progress; R.stage = Math.max(R.stage, 3); }
    if (v.status && v.status.stage && R.stage < STAGES.indexOf(v.status.stage)) R.stage = STAGES.indexOf(v.status.stage);
    var running = v.process ? v.process.running : (v.lock && v.lock.state === 'running');
    if (!R.ended && !running) {
      if (v.status && v.status.state === 'stopped') {
        R.ended = v.status.error ? { type: 'error', code: v.status.code, message: v.status.reason } : { type: 'stopped', code: v.status.code, reason: v.status.reason, finds: v.status.progress ? v.status.progress.finds : 0 };
      } else if (v.process || v.status) {
        R.ended = { type: 'crash', exit: v.process ? v.process.exit_code : null };
      }
    }
    R.log = v.log;
    if (w.quiet) {
      w.quiet = false;
      R.seenFinds = R.finds.length;
      wasEnded = !!R.ended;
    }
    if (R.ended && !wasEnded) {
      if (R.ended.type === 'stopped') announce(stoppedWords(R.ended, w.pausing));
      else if (R.ended.type === 'error') announce(errorWords(R.ended));
      else announce('The hunt ended unexpectedly. Its last saved point is kept.');
    }
    if (R.finds.length > R.seenFinds) {
      R.seenFinds = R.finds.length;
      var f = R.finds[R.finds.length - 1];
      announce('Found and proved: ' + plainName(f.kind) + ', ' + num(f.digits) + ' digits.');
    }
    renderRun();
  }

  function setTile(id, text) { $(id).textContent = text; }

  // "i of n" when the number of sieve stages can be known: one stage for a fixed depth; under the automatic rule
  // (stages to 2^16, 2^17, ...) about log2(depth) - 15 from the depth the estimate panel predicted for this kind
  // and size; else only i.
  function stageWords(R) {
    var i = R.sieve ? R.sieve.stage : 1;
    var fixed = R.depthSetting !== null && R.depthSetting !== undefined && R.depthSetting !== 'auto';
    if (fixed || (R.sieve && R.sieve.share_done !== null && R.sieve.share_done !== undefined)) return i + ' of 1';
    var e = S.lastEst;
    if (e && e.depth > 1 && e.kind === R.kind && e.digits === R.digits) {
      var n = Math.max(1, Math.round(Math.log(e.depth) / Math.LN2) - 15);
      if (i <= n) return i + ' of about ' + n;
    }
    return String(i);
  }

  function renderRun() {
    var w = S.watch;
    if (!w) return;
    var R = w.R;
    var kindName = R.kind ? plainName(R.kind) : w.tag;
    $('h-run').textContent = kindName + (R.digits ? ', ' + num(R.digits) + ' digits' : '');
    $('run-sub').textContent = w.tag + (R.device ? ' · ' + R.device : '');
    var items = $('stages').children;
    for (var i = 0; i < items.length; i++) {
      items[i].className = i < R.stage ? 'done' : (i === R.stage && !R.ended ? 'now' : '');
      if (i === R.stage && !R.ended) items[i].setAttribute('aria-current', 'step'); else items[i].removeAttribute('aria-current');
    }
    var line = '';
    var bar = $('sieve-bar');
    bar.hidden = true;
    if (R.ended) line = '';
    else if (R.stage === 0) line = 'Checking the device…';
    else if (R.stage === 1) line = 'Measuring speed…';
    else if (R.stage === 2) {
      line = 'Sieving: removing numbers with small factors before testing. Stage ' + stageWords(R) + '.';
      if (R.sieve && R.sieve.share_done !== null && R.sieve.share_done !== undefined) {
        var pct = Math.round(R.sieve.share_done * 100);
        bar.hidden = false;
        bar.setAttribute('aria-valuenow', String(pct));
        $('sieve-fill').style.width = pct + '%';
      }
    } else if (R.stage === 3) line = 'Testing: each number gets a quick test with an error check; numbers that pass are proved.';
    else line = 'Proving: a candidate passed; the program is proving each of its numbers.';
    $('stage-line').textContent = line;
    var p = R.p;
    setTile('t-tests', p ? num(p.tests_first) : '–');
    setTile('t-rate', p && p.rate ? (p.rate < 10 ? fixed(p.rate, 2) : fixed(p.rate, 1)) : '–');
    setTile('t-next', p && p.expected_seconds_to_next_find ? '~' + timeWords(p.expected_seconds_to_next_find) : '–');
    setTile('t-finds', p ? num(p.finds) + (p.target ? ' of ' + num(p.target) : '') : String(R.finds.length));
    setTile('t-time', p ? timeWords(p.session_seconds) : '–');
    if (R.minutes && R.startMs) {
      var end = new Date(R.startMs + R.minutes * 60000);
      setTile('t-end', end.toLocaleString('en-GB', { hour: '2-digit', minute: '2-digit', day: R.minutes >= 1440 ? 'numeric' : undefined, month: R.minutes >= 1440 ? 'short' : undefined }));
    } else setTile('t-end', 'none');
    var checks = p && p.checks ? p.checks : null;
    $('checks').textContent = checks ? 'Error checks: ' + num(checks.passed) + ' passed, ' + num(checks.failed) + ' failed' : '';
    $('check-failed').hidden = !((checks && checks.failed > 0) || R.failed);
    // Finds.
    var notice = $('find-notice');
    // Built again only when a new find comes, so that a focused "Show it" keeps the keyboard's focus.
    if (R.finds.length && notice.getAttribute('data-for') !== w.tag + ':' + R.finds.length) {
      var f = R.finds[R.finds.length - 1];
      notice.setAttribute('data-for', w.tag + ':' + R.finds.length);
      clear(notice);
      notice.appendChild(el('b', { text: 'Found and proved: ' }));
      notice.appendChild(document.createTextNode(plainName(f.kind) + ', ' + num(f.digits) + ' digits. '));
      notice.appendChild(el('button', { type: 'button', class: 'btn sm', text: 'Show it', onclick: function () { showFindOf(w.tag, f.certificate); } }));
      notice.hidden = false;
    } else if (!R.finds.length) { notice.hidden = true; notice.removeAttribute('data-for'); }
    // Stop and the end.
    var stopState = $('stop-state');
    var alert = $('run-alert');
    var alertKey = JSON.stringify(R.ended && R.ended.type !== 'stopped' ? R.ended : null);
    // The alert too is built again only when it changes (its Details fold keeps its state).
    if (alert.getAttribute('data-for') !== alertKey) { alert.setAttribute('data-for', alertKey); clear(alert); } else alert = null;
    $('stop-btn').hidden = !!R.ended;
    $('stop-btn').disabled = R.stopping;
    $('pause-btn').hidden = !!R.ended;
    $('pause-btn').disabled = R.stopping;
    var usedUp = R.ended && R.ended.type === 'stopped' && (R.ended.code === 'range_used_up' || R.ended.code === 'no_next_window');
    var canResume = R.ended && R.ended.type === 'stopped' && (R.ended.code === 'interrupted' || R.ended.code === 'time_cap');
    $('resume-btn').hidden = !canResume;
    $('continue-btn').hidden = !R.ended || usedUp;
    $('continue-btn').textContent = canResume ? 'Continue with other settings' : 'Continue';
    $('continue-btn').className = canResume ? 'btn out' : 'btn';
    if (!R.ended) {
      stopState.className = 'small muted';
      stopState.textContent = R.stopping ? (w.pausing ? 'Pausing: saving at the end of the current batch…' : 'Stopping at the end of the current batch…') : '';
    } else if (R.ended.type === 'stopped') {
      stopState.className = '';
      stopState.textContent = stoppedWords(R.ended, w.pausing);
    } else if (R.ended.type === 'error') {
      stopState.textContent = '';
      if (alert) alert.appendChild(errorBox(R.ended));
    } else {
      stopState.textContent = '';
      if (alert) alert.appendChild(errorBox({ code: 'crash', message: 'The hunt ended unexpectedly. Its last saved point is kept.' + (R.ended.exit !== null && R.ended.exit !== undefined ? ' (exit code ' + R.ended.exit + ')' : '') }));
    }
    // Details.
    var d = [];
    if (R.sieveDone) d.push('Sieve depth ' + num(R.sieveDone.depth), num(R.sieveDone.survivors) + ' numbers left after the sieve', 'one find expected every ' + num(Math.round(R.sieveDone.etpf)) + ' tests');
    if (R.why) d.push('device: ' + R.why);
    if (R.pid) d.push('process ' + R.pid);
    $('run-details').textContent = d.join(' · ');
    $('run-log').textContent = (R.log || []).join('\n');
    // The dot on the tab.
    var live = !R.ended;
    $('run-dot').hidden = !live;
    $('run-dot-text').textContent = live ? ' (a hunt is running)' : '';
    $('nav-running').title = live ? 'Running (Alt+2)' : 'No hunt is running. (Alt+2)';
  }

  async function stopOrPause(pause) {
    var w = S.watch;
    if (!w) return;
    try {
      await api('/api/hunt/stop', { tag: w.tag });
      w.pausing = pause;
      w.R.stopping = true;
      renderRun();
    } catch (e) {
      clear($('run-alert')).appendChild(errorBox(e));
    }
  }
  $('stop-btn').addEventListener('click', function () { stopOrPause(false); });
  $('pause-btn').addEventListener('click', function () { stopOrPause(true); });
  $('resume-btn').addEventListener('click', async function () {
    var w = S.watch;
    if (!w) return;
    $('resume-btn').disabled = true;
    try {
      var v = await api('/api/hunt/resume', { tag: w.tag, low_priority: w.low });
      watch(v.tag, v.offset, null, null, w.low);
      $('h-run').focus();
    } catch (e) {
      clear($('run-alert')).appendChild(errorBox(e));
    }
    $('resume-btn').disabled = false;
  });
  $('continue-btn').addEventListener('click', function () {
    if (!S.watch) return;
    var R = S.watch.R;
    go('hunts', false);
    openContinue(S.watch.tag, R.p ? R.p.finds : (R.ended && R.ended.finds) || R.finds.length, R.kind, R.digits);
  });

  // ---------------------------------------------------------------- Hunts and finds

  function stateOf(h) {
    var r = h.reason || '';
    switch (h.state) {
      case 'running': return h.ours ? ['Running', 'run'] : ['Running in another kt (process ' + h.pid + ')', 'run'];
      case 'locked_elsewhere': return ['Locked by computer ' + h.host, 'warn'];
      case 'locked': return ['Locked', 'warn'];
      case 'ended_unexpectedly': return ['Ended unexpectedly', 'warn'];
      case 'finished': return ['Finished', 'idle'];
      case 'range_used_up': return ['Range used up', 'idle'];
      case 'error': return ['Stopped: ' + r, 'warn'];
      default: return ['Stopped', 'idle'];
    }
  }

  async function loadHunts() {
    var msg = clear($('hunts-msg'));
    try {
      var v = await api('/api/hunts');
      $('hunts-folder').textContent = 'In ' + v.results;
      renderHunts(v.hunts || []);
    } catch (e) {
      msg.appendChild(errorBox(e));
    }
  }

  function renderHunts(list) {
    var body = clear($('hunts-body'));
    $('hunts-empty').hidden = list.length > 0;
    $('hunts-panel').hidden = list.length === 0;
    list.forEach(function (h) {
      var st = stateOf(h);
      var acts = el('div', { class: 'actions' });
      var tests = h.tests_live !== undefined && h.tests_live !== null ? h.tests_live : h.tests;
      var finds = h.finds_live !== undefined && h.finds_live !== null ? h.finds_live : h.finds;
      if (h.state === 'running') {
        acts.appendChild(el('button', { type: 'button', class: 'btn out sm', text: 'Show', 'aria-label': 'Show ' + h.tag, onclick: function () { watch(h.tag, null, null, { kind: h.kind, digits: h.digits }); go('running'); } }));
        acts.appendChild(el('button', { type: 'button', class: 'btn stop sm', text: 'Stop', 'aria-label': 'Stop ' + h.tag, onclick: function () {
          api('/api/hunt/stop', { tag: h.tag }).then(function () { $('hunts-msg').textContent = 'Stopping ' + h.tag + ' at the end of the current batch…'; }, function (e) { clear($('hunts-msg')).appendChild(errorBox(e)); });
        } }));
      } else if (h.state === 'range_used_up') {
        acts.appendChild(el('button', { type: 'button', class: 'btn out sm', text: 'New range', 'aria-label': 'New range like ' + h.tag, onclick: function () { newRange(h); } }));
      } else if (['stopped', 'finished', 'error', 'ended_unexpectedly'].indexOf(h.state) >= 0) {
        acts.appendChild(el('button', { type: 'button', class: 'btn sm', text: h.state === 'finished' ? 'Continue with a new target' : 'Continue', 'aria-label': 'Continue ' + h.tag, onclick: function () { openContinue(h.tag, finds, h.kind, h.digits); } }));
      } else if (h.state === 'locked_elsewhere') {
        acts.appendChild(el('span', { class: 'small muted', text: 'This hunt is locked by kt on another computer (' + h.host + '). It is not touched from here.' }));
      }
      if (finds > 0) acts.appendChild(el('button', { type: 'button', class: 'btn out sm', text: 'Finds', 'aria-label': 'Finds of ' + h.tag, onclick: function () { showFinds(h.tag); } }));
      body.appendChild(el('tr', {},
        el('td', { class: 'path', text: h.tag }),
        // A hunt sized by a range shows its range and the digits it spans; the others their digits.
        el('td', { text: plainName(h.kind) + (h.range && h.size ? ', ' + h.size : h.digits ? ', ' + num(h.digits) + ' digits' : ', sized by a range') }),
        el('td', { text: num(finds) + (h.target ? ' of ' + num(h.target) : '') + (h.not_proved ? ' (' + num(h.not_proved) + ' probable ' + plural(h.not_proved, 'prime', 'primes') + ' not proved)' : '') }),
        el('td', { text: num(tests) + ' tests' }),
        el('td', {}, el('span', { class: 'state ' + st[1], text: st[0] })),
        el('td', {}, acts)));
    });
  }

  function newRange(h) {
    S.kind = h.kind;
    var k = kindOf(h.kind);
    if (k) S.count = k.count;
    // A hunt sized by a range (digits 0) keeps the form's size.
    if (h.digits) S.digits = h.digits;
    S.other = PRESETS.indexOf(S.digits) < 0;
    $('other-row').hidden = !S.other;
    $('digits-other').value = String(S.digits);
    S.suffix = hex4();
    S.tagEdited = false;
    $('seed').value = String(rand(1000000));
    renderCounts(); renderKinds(); renderPresets(); kindChanged();
    go('start');
  }

  var contTag = null;
  function openContinue(tag, finds, kind, digits) {
    contTag = tag;
    $('cont-tag').textContent = tag;
    deviceOptions($('cont-device'), false, kind, digits);
    threadOptions($('cont-threads'));
    $('cont-stop-time').checked = false;
    $('cont-stop-finds').checked = false;
    $('cont-count').value = String((finds || 0) + 1);
    $('cont-low').checked = !!(S.settings && S.settings.low_priority);
    contSummary();
    clear($('cont-error'));
    $('continue-panel').hidden = false;
    $('h-continue').focus();
  }

  function contRules() { return stopRules('cont-stop-time', 'cont-amount', 'cont-unit', 'cont-stop-finds', 'cont-count'); }
  function contSummary() { $('cont-summary').textContent = stopSummary(contRules()); }
  ['cont-stop-time', 'cont-amount', 'cont-unit', 'cont-stop-finds', 'cont-count'].forEach(function (id) {
    $(id).addEventListener('input', contSummary);
    $(id).addEventListener('change', contSummary);
  });
  $('cont-cancel').addEventListener('click', function () { $('continue-panel').hidden = true; contTag = null; });
  $('cont-go').addEventListener('click', async function () {
    if (!contTag) return;
    var dv = deviceValue($('cont-device'));
    var r = contRules();
    var body = { tag: contTag, device: dv.device, card: dv.card, threads: threadsValue($('cont-threads')), stop_minutes: r.stop_minutes, stop_finds: r.stop_finds,
                 low_priority: $('cont-low').checked };
    try {
      var v = await api('/api/hunt/continue', body);
      $('continue-panel').hidden = true;
      watch(v.tag, v.offset, r.stop_minutes, null, body.low_priority);
      go('running');
    } catch (e) {
      clear($('cont-error')).appendChild(errorBox(e));
    }
  });

  async function showFinds(tag) {
    var list = clear($('finds-list'));
    $('finds-tag').textContent = tag;
    $('finds-panel').hidden = false;
    try {
      var v = await api('/api/finds?tag=' + encodeURIComponent(tag));
      v.finds.forEach(function (f) {
        list.appendChild(el('li', {},
          el('button', { type: 'button', class: 'linklike', onclick: function () { showFind(f, tag); } }, eqNode(exprText(f.text))),
          el('div', { class: 'small muted', text: plainName(f.kind) + ' · ' + num(f.digits) + ' digits · ✓ proved' })));
      });
    } catch (e) {
      list.appendChild(el('li', {}, errorBox(e)));
    }
    $('h-finds').focus();
  }

  // ---------------------------------------------------------------- A find

  var shownFind = null;
  var shownTag = null;

  // A find of a hunt by its certificate (from the Running screen's notice): the hunt's finds are asked for, so the
  // page has the find's number in its record.
  async function showFindOf(tag, certificate) {
    try {
      var v = await api('/api/finds?tag=' + encodeURIComponent(tag));
      var list = v.finds || [];
      var f = list.filter(function (x) { return x.certificate === certificate; })[0] || list[list.length - 1];
      if (f) showFind(f, tag);
    } catch (e) {
      clear($('run-alert')).appendChild(errorBox(e));
    }
  }

  function showFind(f, tag) {
    shownFind = f;
    shownTag = tag;
    $('find-title').textContent = plainName(f.kind) + ', ' + num(f.digits) + ' digits';
    $('find-sub').textContent = 'Found by the hunt ' + tag + (f.date ? ', ' + dateTimeWords(f.date) : '') + '.';
    var box = clear($('find-members'));
    (f.members || []).forEach(function (m) {
      box.appendChild(el('div', { class: 'member' }, eqNode(exprText(m.text)),
        el('small', { text: num(m.digits) + ' digits · proved prime by ' + m.proof })));
    });
    $('find-cert').textContent = 'Certificate: ' + f.certificate + '.';
    $('find-cert-path').textContent = f.certificate_path || '';
    $('find-cert-text').hidden = true;
    $('find-show-cert').textContent = 'Show certificate';
    $('find-show-cert').setAttribute('aria-expanded', 'false');
    clear($('find-check-result'));
    if (f.checked) $('find-check-result').appendChild(el('p', { class: 'small muted', text: checkedWords(f.checked) }));
    $('find-report').value = '';
    go('find');
    api('/api/find/report?tag=' + encodeURIComponent(tag) + '&n=' + f.n).then(function (r) { if (shownFind === f) $('find-report').value = r.text; },
      function (e) { if (shownFind === f) $('find-report').value = errorWords(e); });
  }

  // "2026-12-10T19:24:18Z" as "10 Dec 2026, 19:24" in this PC's time.
  function dateTimeWords(iso) {
    var t = Date.parse(iso);
    return isNaN(t) ? String(iso) : new Date(t).toLocaleString('en-GB', { day: 'numeric', month: 'short', year: 'numeric', hour: '2-digit', minute: '2-digit' });
  }

  function checkedWords(c) {
    if (!c) return 'Not checked again yet.';
    var parts = [];
    parts.push(c.kt ? 'kt: OK' : 'kt: did not accept it');
    if (c.separate === true) parts.push('separate checker: OK');
    else if (c.separate === false) parts.push('separate checker: did not accept it');
    else parts.push('separate checker: could not run');
    return 'Checked again on ' + dateWords(c.date) + ': ' + parts.join(', ') + '.';
  }

  $('find-show-cert').addEventListener('click', async function () {
    var pre = $('find-cert-text'), btn = $('find-show-cert');
    if (!pre.hidden) { pre.hidden = true; btn.textContent = 'Show certificate'; btn.setAttribute('aria-expanded', 'false'); return; }
    if (!shownFind) return;
    try {
      var c = await api('/api/cert?tag=' + encodeURIComponent(shownTag) + '&n=' + shownFind.n);
      pre.textContent = c.text;
    } catch (e) {
      pre.textContent = errorWords(e);
    }
    pre.hidden = false;
    btn.textContent = 'Hide certificate';
    btn.setAttribute('aria-expanded', 'true');
  });

  $('find-check').addEventListener('click', async function () {
    if (!shownFind) return;
    var out = clear($('find-check-result'));
    var btn = $('find-check');
    btn.disabled = true;
    out.appendChild(el('p', { class: 'small', text: 'Checking again… Without the gmpy2 package the separate checker can take minutes for large numbers (tens of minutes beyond 10,000 digits); this page stays usable meanwhile.' }));
    try {
      var r = await api('/api/find/check', { tag: shownTag, n: shownFind.n });
      clear(out);
      var k = r.kt || {};
      out.appendChild(k.ok
        ? el('p', { class: 'ok', text: '✓ kt’s own checker: OK (' + secondsWords(k.seconds) + ').' })
        : el('p', { class: 'fail', text: '! kt’s own checker did not accept this certificate: ' + (k.reason || 'no reason given') + '. Please report it.' }));
      var p = r.separate || {};
      var how = p.arithmetic_words ? ', computed ' + p.arithmetic_words : '';
      if (p.state === 'ok') out.appendChild(el('p', { class: 'ok', text: '✓ The separate checker: OK (' + secondsWords(p.seconds) + ', Python ' + p.version + how + ').' }));
      else if (p.state === 'fail') out.appendChild(el('p', { class: 'fail', text: '! The separate checker did not accept this certificate' + (p.arithmetic_words ? ' (computed ' + p.arithmetic_words + ')' : '') + '. Please report it.' }));
      else if (p.state === 'no_python') out.appendChild(el('p', { text: 'The separate checker did not run. ' + p.message }));
      else out.appendChild(el('p', { text: 'The separate checker did not run. ' + (p.message || '') }));
      if (p.hint) out.appendChild(el('p', { class: 'small', text: p.hint }));
      if (p.output || p.command) {
        out.appendChild(el('details', {}, el('summary', { text: 'Details' }),
          el('p', { class: 'small path', text: p.command ? 'Command: ' + p.command : '' }),
          el('pre', { class: 'log', text: p.output || '' })));
      }
      shownFind.checked = { date: new Date().toISOString().slice(0, 10), kt: !!k.ok, separate: p.state === 'ok' ? true : (p.state === 'fail' ? false : null) };
    } catch (e) {
      clear(out).appendChild(errorBox(e));
    }
    btn.disabled = false;
  });

  function secondsWords(s) {
    if (s === null || s === undefined) return 'time unknown';
    return s < 1 ? 'under a second' : timeWords(s);
  }

  $('find-open').addEventListener('click', function () { api('/api/open-folder', {}).catch(function () {}); });
  $('find-copy').addEventListener('click', function () {
    if (shownFind) copyText((shownFind.members || []).map(function (m) { return m.text; }).join('\n'), 'find-copy-done');
  });
  $('find-report-copy').addEventListener('click', function () { copyText($('find-report').value, 'find-report-done'); });
  $('find-back').addEventListener('click', function () { go(previous === 'find' ? 'running' : previous); });

  // ---------------------------------------------------------------- Hunts and finds: the Finds part

  var subShown = 'hunts';
  function showSub(which) {
    subShown = which;
    $('sub-hunts').setAttribute('aria-pressed', String(which === 'hunts'));
    $('sub-finds').setAttribute('aria-pressed', String(which === 'finds'));
    $('hunts-part').hidden = which !== 'hunts';
    $('finds-part').hidden = which !== 'finds';
    if (which === 'finds') loadAllFinds(); else loadHunts();
  }
  $('sub-hunts').addEventListener('click', function () { showSub('hunts'); });
  $('sub-finds').addEventListener('click', function () { showSub('finds'); });

  var allFinds = [];
  async function loadAllFinds() {
    var msg = clear($('all-finds-msg'));
    try {
      var v = await api('/api/finds/all');
      $('hunts-folder').textContent = 'In ' + v.results;
      allFinds = v.finds || [];
      var sel = $('finds-filter'), keep = sel.value;
      clear(sel).appendChild(el('option', { value: '', text: 'All kinds' }));
      var seen = {};
      allFinds.forEach(function (f) {
        if (seen[f.kind]) return;
        seen[f.kind] = true;
        sel.appendChild(el('option', { value: f.kind, text: plainName(f.kind) }));
      });
      sel.value = seen[keep] ? keep : '';
      renderAllFinds();
    } catch (e) {
      msg.appendChild(errorBox(e));
    }
  }

  function renderAllFinds() {
    var kind = $('finds-filter').value;
    var list = allFinds.filter(function (f) { return !kind || f.kind === kind; });
    var body = clear($('all-finds-body'));
    $('all-finds-empty').hidden = list.length > 0;
    $('all-finds-panel').hidden = list.length === 0;
    list.forEach(function (f) {
      var text = exprText(f.text);
      var short = text.length > 60 ? text.slice(0, 28) + '…' + text.slice(-28) : text;
      var checked = f.checked ? (f.checked.kt && f.checked.separate === true ? 'yes, by kt and the separate checker' : (f.checked.kt ? 'yes, by kt' : 'did not pass')) : 'not yet';
      body.appendChild(el('tr', {},
        el('td', { class: 'path', title: text }, eqNode(short)),
        el('td', { text: plainName(f.kind) }),
        el('td', { text: num(f.digits) + ' digits' }),
        el('td', { text: f.date ? dateTimeWords(f.date) : 'date unknown' }),
        el('td', { class: 'path', text: f.tag }),
        el('td', { text: checked }),
        el('td', {}, el('button', { type: 'button', class: 'btn out sm', text: 'Open', 'aria-label': 'Open the find ' + short + ' of ' + f.tag, onclick: function () { showFind(f, f.tag); } }))));
    });
  }
  $('finds-filter').addEventListener('change', renderAllFinds);

  // ---------------------------------------------------------------- Tools

  // The kinds as a select, grouped by how many primes they hold.
  function kindSelect(select, keep) {
    var old = keep || select.value || 'twin';
    clear(select);
    [1, 2, 3, 4].forEach(function (n) {
      var list = S.kinds.filter(function (k) { return k.count === n; });
      if (!list.length) return;
      var g = el('optgroup', { label: { 1: 'Single (one prime)', 2: 'Double (two primes)', 3: 'Triple (three primes)', 4: 'Quadruple (four primes)' }[n] });
      list.forEach(function (k) { g.appendChild(el('option', { value: k.name, text: k.plain_name })); });
      select.appendChild(g);
    });
    select.value = kindOf(old) ? old : 'twin';
  }

  function simpleDevices(select) {
    var old = select.value || 'auto';
    clear(select);
    select.appendChild(el('option', { value: 'auto', text: 'Automatic (recommended)' }));
    var d = S.devices;
    select.appendChild(el('option', { value: 'cpu', text: 'Processor' + (d ? ', ' + d.processor.threads + ' threads' : '') }));
    (d ? d.cards : []).forEach(function (c) {
      select.appendChild(el('option', { value: 'gpu:' + c.index, text: 'Graphics card: ' + c.name + ', ' + num(c.memory_mb) + ' MB' }));
    });
    var ok = Array.prototype.some.call(select.options, function (o) { return o.value === old; });
    select.value = ok ? old : 'auto';
  }

  var toolsReady = false;
  function renderTools() {
    if (!toolsReady) { kindSelect($('prove-kind'), 'riesel'); kindSelect($('est-kind'), S.kind); toolsReady = true; proveKindChanged(); }
    simpleDevices($('est-device'));
    var sel = clear($('self-card'));
    var cards = S.devices ? S.devices.cards : [];
    cards.forEach(function (c) { sel.appendChild(el('option', { value: String(c.index), text: c.name + ', ' + num(c.memory_mb) + ' MB' })); });
    if (!cards.length) sel.appendChild(el('option', { value: '', text: S.devices ? 'No graphics card found' : 'Looking for graphics cards…' }));
    sel.disabled = !cards.length;
    $('self-go').disabled = !cards.length;
    if (S.devices && !cards.length && !$('self-result').firstChild) {
      $('self-result').appendChild(el('p', { class: 'small', text: 'No graphics card found. kt will use the processor. That is fine.' }));
    }
  }

  // The numbers that name one candidate: K and m (the forms K·2^m ± 1), b and n (powers of a base b), k and m (roof),
  // or p (the Gaussian and Eisenstein Mersenne norms).
  function proveFields(k) {
    var g = familyOf(k);
    if (g === 'base') return 'bn';
    if (g === 'sparse') return k.param === 'p' ? 'p' : 'km';
    if (g === 'spiral') return 'z';
    return 'km';
  }
  function proveKindChanged() {
    var k = kindOf($('prove-kind').value);
    var f = proveFields(k), roof = familyOf(k) === 'sparse' && f === 'km';
    $('prove-km').hidden = f !== 'km'; $('prove-k-help').hidden = f !== 'km';
    $('prove-bn').hidden = f !== 'bn'; $('prove-b-help').hidden = f !== 'bn';
    $('prove-p-box').hidden = f !== 'p';
    $('prove-z-box').hidden = f !== 'z';
    $('prove-j-box').hidden = !(f === 'z' && k && k.has_j);
    $('prove-k-label').textContent = roof ? 'k' : 'K';
    clear($('prove-k-help')).appendChild(eqNode(roof
      ? 'k: a whole number, a multiple of 3, from 3 and below 2^m. m: the level, from 2; the number is 2^(2m) − k·2^m + 1.'
      : 'K: a whole number, 1 or more, below 2^m. m: the power of two; 2^m means 2 multiplied by itself m times.'));
    clear($('prove-eq'));
    if (k) $('prove-eq').appendChild(el('span', {}, 'The numbers: ', eqNode(k.equation), '. ', eqNode(k.line)));
  }
  $('prove-kind').addEventListener('change', proveKindChanged);

  $('prove-go').addEventListener('click', async function () {
    var k = kindOf($('prove-kind').value);
    if (!k) return;
    var body = { kind: k.name };
    var f = proveFields(k);
    if (f === 'bn') { body.b = Number($('prove-b').value); body.n = Number($('prove-n').value); }
    else if (f === 'p') { body.p = Number($('prove-p').value); }
    else if (f === 'z') {
      body.a = Number($('prove-za').value); body.zb = Number($('prove-zb').value); body.l = Number($('prove-l').value);
      if (k.has_j) body.j = Number($('prove-j').value);
    }
    else { body.k = $('prove-k').value.trim(); body.m = Number($('prove-m').value); }
    var out = clear($('prove-result'));
    var btn = $('prove-go');
    btn.disabled = true;
    out.appendChild(el('p', { class: 'small', text: 'Testing… Large numbers can take minutes or more.' }));
    try {
      var r = await api('/api/tools/prove', body);
      clear(out);
      out.appendChild(r.proved
        ? el('p', { class: 'ok', text: '✓ Proved: every number is prime. The certificate is in the folder certs of the results folder.' })
        : el('p', { class: 'fail', text: r.not_proved
            ? 'Not proved: the number passed the probable-prime test, but the elliptic-curve proof cannot be made for it (see the lines below). It is not counted as a find.'
            : 'Not proved: at least one of the numbers is not prime (composite).' }));
      out.appendChild(el('pre', { class: 'log', text: r.lines.join('\n') }));
      out.appendChild(el('p', { class: 'small muted path', text: r.command }));
    } catch (e) {
      clear(out).appendChild(errorBox(e));
    }
    btn.disabled = false;
  });

  $('est-go').addEventListener('click', async function () {
    var dv = deviceValue($('est-device'));
    var ask = { kind: $('est-kind').value, digits: Number($('est-digits').value), device: dv.device, card: dv.card, measure: true,
                stop_minutes: null, stop_finds: null, exact_digits: true };
    var out = clear($('est-result'));
    var btn = $('est-go');
    btn.disabled = true;
    out.appendChild(el('p', { class: 'small', text: 'Measuring the speed of this PC…' }));
    try {
      var r = await api('/api/estimate', ask);
      clear(out);
      var e = r.estimate || {};
      var dl = el('dl');
      dl.appendChild(el('dt', { text: 'Expected time per find on this PC' }));
      dl.appendChild(el('dd', { text: 'about ' + timeWords(e.seconds_per_find) }));
      if (Array.isArray(e.chance)) {
        dl.appendChild(el('dt', { text: 'Chance of a find' }));
        dl.appendChild(el('dd', { text: 'in 1 day: ' + percent(e.chance[0].probability) + ' · 1 week: ' + percent(e.chance[1].probability) + ' · 1 month: ' + percent(e.chance[2].probability) }));
      }
      dl.appendChild(el('dt', { text: 'Measured on' }));
      dl.appendChild(el('dd', { text: (e.device === 'gpu' ? 'the graphics card' : 'the processor') + ', ' + (e.rate < 10 ? fixed(e.rate, 2) : fixed(e.rate, 1)) + ' tests per second' }));
      if (e.device_choice && e.device_choice.why) {
        dl.appendChild(el('dt', { text: 'Why this device' }));
        dl.appendChild(el('dd', { text: e.device_choice.why }));
      }
      out.appendChild(dl);
    } catch (err) {
      clear(out).appendChild(errorBox(err));
    }
    btn.disabled = false;
  });

  $('self-go').addEventListener('click', async function () {
    var card = Number($('self-card').value);
    var out = clear($('self-result'));
    var btn = $('self-go');
    btn.disabled = true;
    out.appendChild(el('p', { class: 'small', text: 'Checking… about a minute.' }));
    try {
      var r = await api('/api/selftest', { card: card });
      clear(out);
      if (r.passed) out.appendChild(el('p', { class: 'ok', text: '✓ Passed: this device calculates correctly.' }));
      else { out.appendChild(el('p', { class: 'fail', text: '! Failed: see below.' })); out.appendChild(errorBox(r.error || {})); }
    } catch (e) {
      clear(out).appendChild(errorBox(e));
    }
    btn.disabled = false;
  });

  // ---------------------------------------------------------------- Settings, theme and the first run

  function applyTheme(t) {
    if (t === 'light' || t === 'dark') document.documentElement.setAttribute('data-theme', t);
    else document.documentElement.removeAttribute('data-theme');
  }

  // The settings' defaults put into the New hunt form (device, threads, low priority), where they exist.
  function applyDefaults() {
    var s = S.settings;
    if (!s) return;
    var dev = $('device');
    if (Array.prototype.some.call(dev.options, function (o) { return o.value === s.device && !o.disabled; })) dev.value = s.device;
    var th = $('threads'), want = s.threads ? String(s.threads) : 'all';
    if (Array.prototype.some.call(th.options, function (o) { return o.value === want; })) th.value = want;
  }

  var setInfo = null;
  async function loadSettings() {
    clear($('set-error'));
    $('set-done').textContent = '';
    try {
      setInfo = await api('/api/settings');
    } catch (e) {
      $('set-error').appendChild(errorBox(e));
      return;
    }
    var s = setInfo.settings;
    $('set-results').value = s.results || setInfo.default_results;
    var help = 'Where new hunts keep their records and certificates. The program’s own choice is ' + setInfo.default_results + '.';
    if (setInfo.results_from_option) help += ' This window was started with --results ' + setInfo.results_now + ', which it keeps using until it ends.';
    $('set-results-help').textContent = help;
    simpleDevices($('set-device'));
    if (Array.prototype.some.call($('set-device').options, function (o) { return o.value === s.device; })) $('set-device').value = s.device;
    threadOptions($('set-threads'));
    $('set-threads').value = s.threads ? String(s.threads) : 'all';
    $('set-low').checked = !!s.low_priority;
    ['system', 'light', 'dark'].forEach(function (t) { $('theme-' + t).checked = s.theme === t; });
    $('set-idle').value = String(s.idle_minutes);
    var idleHelp = '0 means never. Hunts are not affected: they keep running.';
    if (setInfo.idle_from_option) idleHelp += ' This window was started with --idle-minutes ' + setInfo.idle_minutes_now + ', which it keeps until it ends; the setting is used from the next start.';
    $('set-idle-help').textContent = idleHelp;
    $('set-where').textContent = 'The window keeps its settings, its measured speeds and its checks in ' + setInfo.folder + '.';
    ['err-set-results', 'err-set-idle'].forEach(function (id) { $(id).hidden = true; });
  }

  function settingsJson() {
    var theme = document.querySelector('input[name="theme"]:checked');
    var results = $('set-results').value.trim();
    return {
      results: results === (setInfo && setInfo.default_results) ? null : results,
      device: $('set-device').value || 'auto',
      threads: threadsValue($('set-threads')),
      theme: theme ? theme.value : 'system',
      idle_minutes: Number($('set-idle').value),
      low_priority: $('set-low').checked,
    };
  }

  $('settings-form').addEventListener('submit', async function (ev) {
    ev.preventDefault();
    clear($('set-error'));
    $('set-done').textContent = '';
    ['err-set-results', 'err-set-idle'].forEach(function (id) { $(id).hidden = true; });
    $('set-results').removeAttribute('aria-invalid');
    $('set-idle').removeAttribute('aria-invalid');
    try {
      var v = await api('/api/settings', settingsJson());
      S.settings = v.settings;
      applyTheme(S.settings.theme);
      $('low-priority').checked = !!S.settings.low_priority;
      applyDefaults();
      $('results').value = v.results_now;
      formChanged();
      await loadSettings();
      $('set-done').textContent = 'Saved.';
    } catch (e) {
      var map = { results: ['err-set-results', 'set-results'], idle_minutes: ['err-set-idle', 'set-idle'] };
      var m = e && map[e.field];
      if (m) { $(m[0]).textContent = e.message; $(m[0]).hidden = false; $(m[1]).setAttribute('aria-invalid', 'true'); $(m[1]).focus(); }
      else $('set-error').appendChild(errorBox(e));
    }
  });

  function showWelcome(results) {
    kindSelect($('welcome-kind'), 'twin');
    $('welcome-results').value = results;
    go('welcome');
  }

  async function finishWelcome(useForm) {
    var body = { theme: 'system', idle_minutes: 10, low_priority: true, device: 'auto', threads: null, results: null };
    var results = $('welcome-results').value.trim();
    if (useForm && results) body.results = results;
    $('err-welcome').hidden = true;
    try {
      var v = await api('/api/settings', body);
      S.settings = v.settings;
      $('results').value = v.results_now;
    } catch (e) {
      $('err-welcome').textContent = e.message || errorWords(e);
      $('err-welcome').hidden = false;
      $('welcome-results').setAttribute('aria-invalid', 'true');
      $('welcome-results').focus();
      return;
    }
    if (useForm) {
      var k = kindOf($('welcome-kind').value);
      if (k) { S.kind = k.name; S.count = k.count; renderCounts(); renderKinds(); kindChanged(); }
    }
    formChanged();
    go('start');
  }
  $('welcome-go').addEventListener('click', function () { finishWelcome(true); });
  $('welcome-skip').addEventListener('click', function () { finishWelcome(false); });

  // Help: the server's real idle time (from --idle-minutes or Settings).
  function helpIdle(st) {
    if (!st || st.idle_minutes === undefined) return;
    var m = st.idle_minutes;
    var from = st.idle_from_option ? ' (set with --idle-minutes when kt gui was started)' : ' (set in Settings)';
    $('help-idle').textContent = m > 0
      ? 'When no window has been open for ' + minutesWords(Math.round(m * 100) / 100) + from + ', the page’s server ends by itself. Hunts go on.'
      : 'The page’s server does not end by itself' + from + '. Hunts go on whether it runs or not.';
  }

  // ---------------------------------------------------------------- start-up and the heartbeat

  async function heartbeat() {
    try {
      var st = await api('/api/state');
      helpIdle(st);
      if (!S.watch) {
        var mine = (st.hunts || []).filter(function (h) { return h.running; });
        if (mine.length) watch(mine[0].tag);
      }
    } catch (e) { /* the bar says it */ }
    if (S.watch) pollHunt();
  }

  async function init() {
    $('seed').value = String(rand(1000000));
    renderCounts();
    renderPresets();
    var all;
    try {
      all = await Promise.all([api('/api/kinds'), api('/api/state'), api('/api/settings')]);
      S.kinds = all[0].kinds || [];
      $('results').value = all[1].results;
      helpIdle(all[1]);
      S.settings = all[2].settings;
      applyTheme(S.settings.theme);
    } catch (e) {
      clear($('start-error')).appendChild(errorBox(e));
      return;
    }
    $('low-priority').checked = !!S.settings.low_priority;
    renderKinds();
    renderLimits();
    renderDevices();
    threadOptions($('threads'));
    applyDefaults();
    formChanged();
    if (all[2].first_run) showWelcome(all[1].results);
    heartbeat();
    setInterval(heartbeat, 2000);
    try {
      S.devices = await api('/api/devices');
      renderDevices();
      threadOptions($('threads'));
      applyDefaults();
      formChanged();
    } catch (e) { /* shown when a device is used */ }
  }

  init();
})();
