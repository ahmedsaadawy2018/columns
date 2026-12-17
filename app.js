/* ============================================================
   محرك حساب قطاع عمود خرساني مسلح - ECP 203 / ACI 318
   كل الوحدات داخل المحرك: N و mm  (الواجهة تستخدم kN و kN.m)
   ============================================================ */
(function (root) {
  'use strict';

  var ES = 200000;          // معامل مرونة الحديد MPa
  var DEG = Math.PI / 180;

  /* ---------- هندسة القطاع ---------- */
  function spread(L, cover, dia, n) {
    var a = cover + dia / 2, b = L - cover - dia / 2;
    if (n <= 1) return [L / 2];
    var out = [];
    for (var i = 0; i < n; i++) out.push(a + (b - a) * i / (n - 1));
    return out;
  }

  function makeSection(b, h, cover, dia, nx, ny) {
    var A = Math.PI * dia * dia / 4;
    var xs = spread(b, cover, dia, nx), ys = spread(h, cover, dia, ny);
    var bars = [];
    for (var i = 0; i < nx; i++) {
      for (var j = 0; j < ny; j++) {
        if (i === 0 || i === nx - 1 || j === 0 || j === ny - 1) {
          bars.push({ x: xs[i], y: ys[j], A: A });
        }
      }
    }
    return { b: b, h: h, cover: cover, dia: dia, nx: nx, ny: ny, bars: bars,
             As: bars.length * A, n: bars.length };
  }

  /* أقل مسافة صافية بين الأسياخ على أي وش (mm) */
  function minClearSpacing(sec) {
    var xs = [], ys = [];
    sec.bars.forEach(function (p) {
      if (!xs.some(function (v) { return Math.abs(v - p.x) < 1e-6; })) xs.push(p.x);
      if (!ys.some(function (v) { return Math.abs(v - p.y) < 1e-6; })) ys.push(p.y);
    });
    xs.sort(function (a, b) { return a - b; });
    ys.sort(function (a, b) { return a - b; });
    var m = Infinity;
    for (var i = 1; i < xs.length; i++) m = Math.min(m, xs[i] - xs[i - 1] - sec.dia);
    for (var j = 1; j < ys.length; j++) m = Math.min(m, ys[j] - ys[j - 1] - sec.dia);
    return m;
  }

  /* أقصى مسافة بين أسياخ مدعومة على أي وش (mm) */
  function maxBarSpacing(sec) {
    var xs = [], ys = [];
    sec.bars.forEach(function (p) {
      if (!xs.some(function (v) { return Math.abs(v - p.x) < 1e-6; })) xs.push(p.x);
      if (!ys.some(function (v) { return Math.abs(v - p.y) < 1e-6; })) ys.push(p.y);
    });
    xs.sort(function (a, b) { return a - b; });
    ys.sort(function (a, b) { return a - b; });
    var m = 0;
    for (var i = 1; i < xs.length; i++) m = Math.max(m, xs[i] - xs[i - 1]);
    for (var j = 1; j < ys.length; j++) m = Math.max(m, ys[j] - ys[j - 1]);
    return m;
  }

  /* معلومات الأوش: هل فيه أسياخ وسطانية ومحتاجة تعليق؟ */
  function faceInfo(sec) {
    var rows = {}, cols = {};
    sec.bars.forEach(function (p) {
      (rows[p.y] = rows[p.y] || []).push(p.x);
      (cols[p.x] = cols[p.x] || []).push(p.y);
    });
    var hasInterior = false, maxGap = 0;
    function scan(obj) {
      Object.keys(obj).forEach(function (k) {
        var a = obj[k].sort(function (x, y) { return x - y; });
        if (a.length > 2) {
          hasInterior = true;
          for (var i = 1; i < a.length; i++) maxGap = Math.max(maxGap, a[i] - a[i - 1]);
        }
      });
    }
    scan(rows); scan(cols);
    return { hasInterior: hasInterior, maxGap: maxGap, clearGap: maxGap - sec.dia };
  }

  /* ---------- قص المستطيل بخط مستقيم (لحساب مساحة بلوك الضغط) ---------- */
  function clipPoly(poly, nx, ny, uMin) {
    var out = [];
    for (var i = 0; i < poly.length; i++) {
      var p = poly[i], q = poly[(i + 1) % poly.length];
      var up = p[0] * nx + p[1] * ny - uMin;
      var uq = q[0] * nx + q[1] * ny - uMin;
      var pin = up >= 0, qin = uq >= 0;
      if (pin) out.push(p);
      if (pin !== qin) {
        var t = up / (up - uq);
        out.push([p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t]);
      }
    }
    return out;
  }

  function areaCentroid(poly) {
    var A = 0, cx = 0, cy = 0;
    for (var i = 0; i < poly.length; i++) {
      var p = poly[i], q = poly[(i + 1) % poly.length];
      var cr = p[0] * q[1] - q[0] * p[1];
      A += cr;
      cx += (p[0] + q[0]) * cr;
      cy += (p[1] + q[1]) * cr;
    }
    A = A / 2;
    if (Math.abs(A) < 1e-9) return { A: 0, x: 0, y: 0 };
    return { A: Math.abs(A), x: Math.abs(cx / (6 * A)), y: Math.abs(cy / (6 * A)) };
  }

  /* ---------- نقطة واحدة على منحنى التفاعل ---------- */
  /* mat: {fc, fcd, fyd, epsCu, beta1, code}  */
  function pointAt(sec, mat, nx, ny, uMax, c) {
    var uNA = uMax - c;
    var a = mat.beta1 * c;
    var poly = [[0, 0], [sec.b, 0], [sec.b, sec.h], [0, sec.h]];
    var clip = clipPoly(poly, nx, ny, uMax - a);
    var cc = areaCentroid(clip);
    var Cc = mat.fcd * cc.A;
    var P = Cc;
    var Mx = Cc * (cc.y - sec.h / 2);
    var My = Cc * (cc.x - sec.b / 2);
    var uBlock = uMax - a;
    for (var i = 0; i < sec.bars.length; i++) {
      var bar = sec.bars[i];
      var u = bar.x * nx + bar.y * ny;
      var eps = mat.epsCu * (u - uNA) / c;
      var fs = Math.max(-mat.fyd, Math.min(mat.fyd, ES * eps));
      if (u >= uBlock) fs -= mat.fcd;   // الخرسانة المحسوبة في البلوك تشمل مكان السيخ
      var F = bar.A * fs;
      P += F;
      Mx += F * (bar.y - sec.h / 2);
      My += F * (bar.x - sec.b / 2);
    }
    return { P: P, Mx: Mx, My: My, c: c, Cc: Cc, a: a, epsT: extremeTensionStrain(sec, mat, nx, ny, uNA, c) };
  }

  function extremeTensionStrain(sec, mat, nx, ny, uNA, c) {
    var mn = Infinity;
    for (var i = 0; i < sec.bars.length; i++) {
      var b = sec.bars[i];
      var u = b.x * nx + b.y * ny;
      mn = Math.min(mn, u);
    }
    return mat.epsCu * (mn - uNA) / c;   // سالب = شد
  }

  function phiACI(epsT, fy) {
    var ety = fy / ES;
    if (epsT >= -ety) return 0.65;                 // انضغاط محكوم
    if (epsT <= -(ety + 0.003)) return 0.90;       // شد محكوم
    return 0.65 + 0.25 * ((-epsT) - ety) / 0.003;
  }

  /* ---------- منحنى تفاعل أحادي المحور (للعرض على الشيت) ---------- */
  function uniaxialCurve(sec, mat, axis, n) {
    var nx, ny;
    if (axis === 'x') { nx = 0; ny = 1; } else { nx = 1; ny = 0; }
    var uMax = nx * sec.b + ny * sec.h;
    var out = [];
    n = n || 40;
    var cMin = 0.02 * Math.min(sec.b, sec.h), cMax = 4 * Math.max(sec.b, sec.h);
    for (var k = 0; k < n; k++) {
      var c = cMin * Math.pow(cMax / cMin, k / (n - 1));
      var pt = pointAt(sec, mat, nx, ny, uMax, c);
      var phi = mat.code === 'ACI' ? phiACI(pt.epsT, mat.fy) : 1;
      var P = pt.P * phi, M = (axis === 'x' ? Math.abs(pt.Mx) : Math.abs(pt.My)) * phi;
      out.push({ P: P, M: M, c: c, epsT: pt.epsT, phi: phi });
    }
    return out;
  }

  /* ---------- سطح التفاعل الثنائي المحور ---------- */
  function surface(sec, mat, nTheta, nC) {
    nTheta = nTheta || 13; nC = nC || 26;
    var curves = [];
    for (var t = 0; t < nTheta; t++) {
      var th = (Math.PI / 2) * t / (nTheta - 1);
      var nx = Math.cos(th), ny = Math.sin(th);
      var uMax = nx * sec.b + ny * sec.h;
      var pts = [];
      var cMin = 0.02 * Math.min(sec.b, sec.h), cMax = 5 * Math.max(sec.b, sec.h);
      for (var k = 0; k < nC; k++) {
        var c = cMin * Math.pow(cMax / cMin, k / (nC - 1));
        var p = pointAt(sec, mat, nx, ny, uMax, c);
        var phi = mat.code === 'ACI' ? phiACI(p.epsT, mat.fy) : 1;
        pts.push({ P: p.P * phi, Mx: p.Mx * phi, My: p.My * phi, c: c, epsT: p.epsT, phi: phi });
      }
      curves.push({ theta: th, pts: pts });
    }
    return curves;
  }

  /* قدرة العزم عند حمل محوري معين واتجاه عزم معين */
  function momentCapacityAt(curves, Pdem, dirAngle) {
    // لكل منحنى: نجد النقطة عند P = Pdem (استيفاء خطي)، ثم الاتجاه
    var contour = [];
    for (var i = 0; i < curves.length; i++) {
      var pts = curves[i].pts, hit = null;
      for (var k = 0; k < pts.length - 1; k++) {
        var a = pts[k], b = pts[k + 1];
        if ((a.P - Pdem) * (b.P - Pdem) <= 0) {
          var f = (Pdem - a.P) / (b.P - a.P);
          hit = { Mx: a.Mx + (b.Mx - a.Mx) * f, My: a.My + (b.My - a.My) * f, P: Pdem };
          break;
        }
      }
      if (hit) contour.push(hit);
    }
    if (!contour.length) return null;
    // نحوّل لإحداثيات (My , Mx) ونرتب حسب الزاوية
    var arr = contour.map(function (p) {
      return { x: Math.abs(p.My), y: Math.abs(p.Mx), ang: Math.atan2(Math.abs(p.Mx), Math.abs(p.My)) };
    }).sort(function (a, b) { return a.ang - b.ang; });
    var target = Math.atan2(Math.abs(dirAngle.mx), Math.abs(dirAngle.my));
    if (target <= arr[0].ang) return scaleTo(arr[0], target);
    for (var j = 0; j < arr.length - 1; j++) {
      if (target >= arr[j].ang && target <= arr[j + 1].ang) {
        var f2 = (target - arr[j].ang) / (arr[j + 1].ang - arr[j].ang || 1);
        var r = Math.hypot(arr[j].x, arr[j].y) * (1 - f2) + Math.hypot(arr[j + 1].x, arr[j + 1].y) * f2;
        return { M: r, Mx: r * Math.sin(target), My: r * Math.cos(target), contour: arr };
      }
    }
    return scaleTo(arr[arr.length - 1], target);
  }
  function scaleTo(p, target) {
    var r = Math.hypot(p.x, p.y);
    return { M: r, Mx: r * Math.sin(target), My: r * Math.cos(target) };
  }

  /* ============================================================
     ACI 318 : معاملات المادة
     ============================================================ */
  function matACI(fc, fy) {
    var b1 = fc <= 28 ? 0.85 : Math.max(0.65, 0.85 - 0.05 * (fc - 28) / 7);
    return { code: 'ACI', fc: fc, fy: fy, fcd: 0.85 * fc, fyd: fy,
             epsCu: 0.003, beta1: b1 };
  }
  /* ECP 203 : معاملات المادة مع معاملي الأمان المتغيرين مع e/t */
  function matECP(fcu, fy, eOverT) {
    var gc = Math.max(1.50, 1.75 - 0.50 * eOverT);
    var gs = Math.max(1.15, 1.36 - 0.43 * eOverT);
    return { code: 'ECP', fc: fcu, fy: fy, gc: gc, gs: gs,
             fcd: 0.67 * fcu / gc, fyd: fy / gs,
             epsCu: 0.0035, beta1: 0.80 };
  }

  /* ============================================================
     تصميم ACI 318
     ============================================================ */
  function aciDesign(inp) {
    var b = inp.b, h = inp.h, cover = inp.cover, fy = inp.fy;
    var fcu = inp.fcu, fc = inp.fcp || 0.8 * fcu;
    var Pu = inp.Pu * 1000, Mux = inp.Mux * 1e6, Muy = inp.Muy * 1e6;
    var Ag = b * h;
    var res = { code: 'ACI', fc: fc, fy: fy, Ag: Ag, steps: [], notes: [], warn: [] };

    /* ---- النحافة ---- */
    var sl = aciSlender(inp, fc, b, h);
    res.slender = sl;
    var MuxD = sl.Mc_x, MuyD = sl.Mc_y;   // عزوم التصميم بعد التكبير

    var mat0 = matACI(fc, fy);
    var phiC = 0.65;
    var Po = 0.85 * fc * (Ag - 0) + fy * 0;   // يُعاد حسابه مع كل ترتيب
    /* ---- بحث عن ترتيب ---- */
    var best = searchLayout(function (sec) {
      var Ast = sec.As;
      if (Ast < 0.01 * Ag) return { ok: false, ratio: 9 };      /* 10.6.1.1 */
      if (Ast > 0.08 * Ag) return { ok: false, ratio: 9 };
      var Po_ = 0.85 * fc * (Ag - Ast) + fy * Ast;
      var capAx = 0.80 * phiC * Po_;
      if (Pu > capAx) return { ok: false, ratio: Pu / capAx };
      var mat = matACI(fc, fy);
      var surf = surface(sec, mat, 9, 22);
      var cap = momentCapacityAt(surf, Pu, { mx: MuxD, my: MuyD });
      if (!cap) return { ok: false, ratio: 9 };
      var Md = Math.hypot(MuxD, MuyD);
      return { ok: Md <= cap.M, ratio: Md / cap.M, cap: cap, surf: surf, Po: Po_, capAx: capAx };
    }, inp);

    res.layout = best.sec;
    res.As = best.sec.As;
    res.mu = best.sec.As / Ag;
    res.failed = !!best.failed;
    res.Po = best.info.Po || (0.85 * fc * (Ag - res.As) + fy * res.As);
    res.capAx = best.info.capAx || 0.80 * phiC * res.Po;
    res.capM = best.info.cap ? best.info.cap.M : 0;
    res.utilization = Math.max(Pu / res.capAx, best.info.cap ? Math.hypot(MuxD, MuyD) / best.info.cap.M : 9);
    res.mat = matACI(fc, fy);

    /* ترتيب نهائي بدقة أعلى */
    var mat = matACI(fc, fy);
    var surf = surface(best.sec, mat, 15, 30);
    var cap = momentCapacityAt(surf, Pu, { mx: MuxD, my: MuyD });
    res.surface = surf;
    res.capM = cap ? cap.M : 0;
    res.utilization = Math.max(Pu / res.capAx, cap ? Math.hypot(MuxD, MuyD) / cap.M : 9);

    /* الحديد المطلوب نظريًا (بتدوير مساحة الأسياخ مع نفس الترتيب) */
    res.AsReq = minAsTheory(best.sec, inp, function (sec) {
      var Ast = sec.As;
      var Po_ = 0.85 * fc * (Ag - Ast) + fy * Ast;
      if (Pu > 0.80 * phiC * Po_) return false;
      var m = matACI(fc, fy);
      var s2 = surface(sec, m, 9, 20);
      var c2 = momentCapacityAt(s2, Pu, { mx: MuxD, my: MuyD });
      return !!c2 && Math.hypot(MuxD, MuyD) <= c2.M;
    });

    /* ---- الكانات ---- */
    res.tie = aciTie(best.sec, fy, inp.tieDia);
    /* ---- حدود الحديد ---- */
    res.limits = {
      min: 0.01 * Ag, max: 0.08 * Ag,
      okMin: best.sec.As >= 0.01 * Ag, okMax: best.sec.As <= 0.08 * Ag,
      minBars: 4, okBars: best.sec.n >= 4
    };
    res.spacing = { min: minClearSpacing(best.sec), max: maxBarSpacing(best.sec) };
    var fci = faceInfo(best.sec);
    res.crossties = fci.hasInterior && fci.clearGap > 150;
    res.incomplete = !!res.slender.incomplete;
    res.supportGap = fci.clearGap;
    return res;
  }

  function aciSlender(inp, fc, b, h) {
    var k = inp.k, lu = inp.lu, braced = inp.braced;
    var Ec = 4700 * Math.sqrt(fc);
    var out = { k: k, lu: lu, braced: braced, Ec: Ec, delta: 1, applied: false };
    var axes = [
      { name: 'x', depth: h, r: 0.3 * h, M2: inp.Mux * 1e6, M1r: inp.M1M2x },
      { name: 'y', depth: b, r: 0.3 * b, M2: inp.Muy * 1e6, M1r: inp.M1M2y }
    ];
    out.axes = axes.map(function (ax) {
      var lam = k * lu / ax.r;
      var lim = braced ? Math.min(34 + 12 * ax.M1r, 40) : 22;
      var o = { name: ax.name, lambda: lam, limit: lim, slender: lam > lim, r: ax.r };
      /* M2,min = Pu(0.6 + 0.03h) — بيطبق مع طريقة تكبير العزوم (6.6.4.5.4) */
      var M2min = inp.Pu * 1000 * (0.6 + 0.03 * ax.depth);
      o.M2min = M2min;
      var M2 = ax.M2;
      if (!braced) { o.Mc = ax.M2; o.delta = 1; o.M2 = ax.M2; o.note = 'unbraced'; return o; }
      if (!o.slender) { o.Mc = ax.M2; o.delta = 1; o.M2 = ax.M2; return o; }
      if (inp.Mux <= 1e-6 && inp.Muy <= 1e-6 && ax.name === 'y') {
        /* مش بنطبق الحد الأدنى على المحورين مع بعض */
        o.Mc = 0; o.delta = 1; o.M2 = 0; return o;
      }
      M2 = Math.max(ax.M2, M2min);
      o.M2 = M2; o.M2first = ax.M2;
      var Ig = (ax.name === 'x' ? b : h) * Math.pow(ax.depth, 3) / 12;
      var EI = 0.4 * Ec * Ig / (1 + (inp.betaDns || 0));
      var Pc = Math.PI * Math.PI * EI / Math.pow(k * lu, 2);
      var Cm = Math.max(0.4, 0.6 - 0.4 * ax.M1r);
      if (M2min > ax.M2) Cm = 1.0;
      var den = 1 - inp.Pu * 1000 / (0.75 * Pc);
      var delta = den > 0 ? Math.max(1, Cm / den) : 99;
      o.Ig = Ig; o.EI = EI; o.Pc = Pc; o.Cm = Cm; o.delta = delta;
      o.Mc = delta * M2;
      o.capped = o.Mc > 1.4 * ax.M2 && ax.M2 > 0;
      return o;
    });
    out.incomplete = !braced;   /* إطار غير مقيد: محتاج تكبير عزوم الانحراف (6.6.4.6) */
    out.Mc_x = out.axes[0].Mc;
    out.Mc_y = out.axes[1].Mc;
    out.slender = out.axes[0].slender || out.axes[1].slender;
    return out;
  }

  function aciTie(sec, fy, tieDia) {
    var db = sec.dia;
    var dt = tieDia || (db <= 32 ? 10 : 13);
    var s1 = 16 * db, s2 = 48 * dt, s3 = Math.min(sec.b, sec.h);
    var s = Math.min(s1, s2, s3);
    return { dia: dt, s: Math.floor(s / 10) * 10, s1: s1, s2: s2, s3: s3,
             rule: 's ≤ min(16db , 48db.tie , أصغر بعد للقطاع)' };
  }

  /* ============================================================
     تصميم ECP 203
     ============================================================ */
  function ecpDesign(inp) {
    var b = inp.b, h = inp.h, cover = inp.cover, fy = inp.fy, fcu = inp.fcu;
    var Pu = inp.Pu * 1000, Mux = inp.Mux * 1e6, Muy = inp.Muy * 1e6;
    var Ag = b * h;
    var res = { code: 'ECP', fc: fcu, fy: fy, Ag: Ag };

    /* العزم الأصغر المسموح: لا يقل الانحراف عن e_min = max(0.05t , 20mm) */
    var eMinX = Math.max(0.05 * h, 20), eMinY = Math.max(0.05 * b, 20);
    var MuxD = Math.max(Mux, Pu * eMinX), MuyD = Math.max(Muy, Pu * eMinY);
    var eMinAxis = null;
    if (Mux <= 1e-6 && Muy <= 1e-6) {
      /* حمل محوري بحت: الحد الأدنى للانحراف على محور واحد فقط (المحور الأضعف) */
      if (h <= b) { MuxD = Pu * eMinX; MuyD = 0; eMinAxis = 'x'; }
      else { MuyD = Pu * eMinY; MuxD = 0; eMinAxis = 'y'; }
    } else {
      /* عزم فعلي في اتجاه: الحد الأدنى بيتطبق على الاتجاه اللي فيه عزم بس */
      MuxD = Mux > 1e-6 ? Math.max(Mux, Pu * eMinX) : 0;
      MuyD = Muy > 1e-6 ? Math.max(Muy, Pu * eMinY) : 0;
    }
    res.eMinAxis = eMinAxis;
    res.eMinX = eMinX; res.eMinY = eMinY;
    res.MuxMin = Pu * eMinX; res.MuyMin = Pu * eMinY;
    res.MuxD = MuxD; res.MuyD = MuyD;

    /* نسبة الانحراف لأهم محور (تُستخدم في معاملي الأمان) */
    var etX = Pu > 0 ? MuxD / (Pu * h) : 0;
    var etY = Pu > 0 ? MuyD / (Pu * b) : 0;
    var etGov = Math.max(etX, etY);
    res.etX = etX; res.etY = etY; res.etGov = etGov;
    var mat = matECP(fcu, fy, etGov);
    res.mat = mat;

    var capAxFn = function (Ast) { return 0.35 * fcu * (Ag - Ast) + 0.67 * fy * Ast; };
    var muMaxAg = (inp.colType === 'corner' ? 0.06 : (inp.colType === 'edge' ? 0.05 : 0.04)) * Ag;
    res.capAx = capAxFn(0);

    /* النحافة */
    res.slender = ecpSlender(inp, b, h);

    var best = searchLayout(function (sec) {
      if (sec.As < 0.008 * Ag) return { ok: false, ratio: 9 };
      if (sec.As > muMaxAg) return { ok: false, ratio: 9 };
      var capAx = capAxFn(sec.As);
      if (Pu > capAx) return { ok: false, ratio: Pu / capAx };
      var surf = surface(sec, mat, 9, 22);
      var cap = momentCapacityAt(surf, Pu, { mx: MuxD, my: MuyD });
      if (!cap) return { ok: false, ratio: 9 };
      var Md = Math.hypot(MuxD, MuyD);
      return { ok: Md <= cap.M, ratio: Md / cap.M, cap: cap, capAx: capAx };
    }, inp);

    res.layout = best.sec;
    res.As = best.sec.As;
    res.mu = best.sec.As / Ag;
    res.failed = !!best.failed;
    res.capAx = capAxFn(best.sec.As);
    var surf = surface(best.sec, mat, 15, 30);
    var cap = momentCapacityAt(surf, Pu, { mx: MuxD, my: MuyD });
    res.surface = surf;
    res.capM = cap ? cap.M : 0;
    res.utilization = Math.max(Pu / res.capAx, cap ? Math.hypot(MuxD, MuyD) / cap.M : 9);

    res.AsReq = minAsTheory(best.sec, inp, function (sec) {
      if (Pu > capAxFn(sec.As)) return false;
      var s2 = surface(sec, mat, 9, 20);
      var c2 = momentCapacityAt(s2, Pu, { mx: MuxD, my: MuyD });
      return !!c2 && Math.hypot(MuxD, MuyD) <= c2.M;
    });

    res.tie = ecpTie(best.sec, fy, inp.tieDia);
    var muMax = inp.colType === 'corner' ? 0.06 : (inp.colType === 'edge' ? 0.05 : 0.04);
    res.muMax = muMax;
    res.limits = {
      min: 0.008 * Ag, max: muMax * Ag,
      okMin: best.sec.As >= 0.008 * Ag, okMax: best.sec.As <= muMax * Ag,
      minBars: 4, okBars: best.sec.n >= 4
    };
    res.spacing = { min: minClearSpacing(best.sec), max: maxBarSpacing(best.sec) };
    res.incomplete = res.slender.slender;
    return res;
  }

  function ecpSlender(inp, b, h) {
    var k = inp.k, lu = inp.lu, braced = inp.braced;
    var le = k * lu;
    var axes = [
      { name: 'x', depth: h }, { name: 'y', depth: b }
    ];
    var out = { le: le, k: k, lu: lu, braced: braced };
    out.axes = axes.map(function (ax) {
      var t = ax.depth;
      var lamT = le / t;
      var i = t / Math.sqrt(12);
      var lamI = le / i;
      var limT = braced ? 15 : 10, limI = braced ? 50 : 35;
      return { name: ax.name, t: t, lamT: lamT, lamI: lamI, limT: limT, limI: limI,
               slender: (lamT > limT || lamI > limI) };
    });
    out.slender = out.axes[0].slender || out.axes[1].slender;
    return out;
  }

  function ecpTie(sec, fy, tieDia) {
    var db = sec.dia;
    var dt = Math.max(8, tieDia || 8);
    var per = 2 * ((sec.b - 2 * sec.cover) + (sec.h - 2 * sec.cover));
    var Ast = Math.PI * dt * dt / 4;
    /* سقف المسافة من نسبة الكانات الحجمية μst = (Ast × محيط الكانة) / (Ac × s) ≥ 0.0025 */
    var sByVol = Ast * per / (sec.b * sec.h * 0.0025);
    var s = Math.min(200, 15 * db, Math.min(sec.b, sec.h), sByVol);
    s = Math.floor(s / 10) * 10;
    var muSt = Ast * per / (sec.b * sec.h * s);
    return { dia: dt, s: s, muSt: muSt, muStMin: 0.0025, ok: muSt >= 0.0025,
             rule: 's ≤ min(200 , 15db , أصغر بعد) و μst ≥ 0.0025' };
  }

  /* ============================================================
     بحث عن ترتيب الأسياخ
     ============================================================ */
  var DIAS = [12, 14, 16, 18, 20, 22, 25];
  function searchLayout(check, inp) {
    var cands = [];
    var dias = inp.barDia ? [inp.barDia] : DIAS;
    for (var d = 0; d < dias.length; d++) {
      for (var nx = 2; nx <= 7; nx++) {
        for (var ny = 2; ny <= 7; ny++) {
          if ((nx - 1) * (ny - 1) > 25) continue;  /* أقصى عدد أسياخ 24 */
          var sec = makeSection(inp.b, inp.h, inp.cover, dias[d], nx, ny);
          if (sec.n < 4) continue;
          cands.push(sec);
        }
      }
    }
    cands.sort(function (a, b) { return a.As - b.As || a.n - b.n || a.dia - b.dia; });
    var firstFail = null;
    for (var i = 0; i < cands.length; i++) {
      var sec = cands[i];
      var clr = minClearSpacing(sec);
      var minClr = inp.code === 'ACI' ? Math.max(40, 1.5 * sec.dia) : Math.max(25, sec.dia);
      if (clr < minClr) continue;
      /* التعليق الجانبي بيخص الأسياخ الوسطانية بس (أسياخ الأركان مدعومة بأركان الكانة).
         ACI 25.7.2.3: الصافي ≤ 150مم (أو كانة داخلية). ECP: المسافة بين الأسياخ ≤ 250مم. */
      var fi = faceInfo(sec);
      if (fi.hasInterior) {
        if (inp.code === 'ACI') { if (fi.clearGap > 300) continue; }
        else { if (fi.maxGap > 250) continue; }
      }
      if (sec.As > 0.08 * inp.b * inp.h && inp.code === 'ACI') continue;
      var info = check(sec);
      if (info.ok) return { sec: sec, info: info };
      if (!firstFail) firstFail = { sec: sec, info: info };
    }
    /* مفيش ترتيب ناجح: نرجّع أكبر ترتيب ممكن مع رسالة */
    var fallback = cands[cands.length - 1];
    return { sec: fallback, info: check(fallback), failed: true };
  }

  function minAsTheory(sec, inp, pass) {
    /* بتدوير مساحة السيخ (نفس المواضع) نلاقي أقل As يعدّي */
    var lo = 0.0005, hi = 1.0, best = null;
    var s1 = { b: sec.b, h: sec.h, cover: sec.cover, dia: sec.dia, nx: sec.nx, ny: sec.ny,
               bars: sec.bars.map(function (p) { return { x: p.x, y: p.y, A: p.A }; }),
               As: sec.As, n: sec.n };
    if (!pass(s1)) return null;
    for (var it = 0; it < 26; it++) {
      var mid = (lo + hi) / 2;
      var s2 = { b: sec.b, h: sec.h, cover: sec.cover, dia: sec.dia, nx: sec.nx, ny: sec.ny,
                 bars: sec.bars.map(function (p) { return { x: p.x, y: p.y, A: p.A * mid }; }),
                 As: sec.As * mid, n: sec.n };
      if (pass(s2)) { best = s2.As; hi = mid; } else { lo = mid; }
    }
    if (!best) return null;
    return best;
  }

  /* ============================================================
     جدول التسليح (بار شيدول)
     ============================================================ */
  function barSchedule(sec, tie, lu, opts) {
    opts = opts || {};
    var lap = opts.lap || 40;           /* وصلة التراكب = 40db (فرضية معلنة) */
    var hook = opts.hook || 10;         /* خطاف الكانة = 10db (فرضية معلنة) */
    var cover = sec.cover;
    var db = sec.dia, dt = tie.dia;
    var massPerM = function (d) { return d * d / 162; };   /* كجم/م للحديد (كثافة 7850) */
    var longLen = (lu + lap * db) / 1000;                  /* متر */
    var longRow = {
      mark: 'A', count: sec.n, dia: db, shape: 'سيخ طولي مستقيم',
      lenEach: longLen, total: sec.n * longLen,
      unitW: massPerM(db), weight: sec.n * longLen * massPerM(db)
    };
    var tiePerim = 2 * ((sec.b - 2 * cover - dt) + (sec.h - 2 * cover - dt));
    var tieLen = (tiePerim + 2 * hook * dt) / 1000;
    var nTies = Math.floor(lu / tie.s) + 1;
    var tieRow = {
      mark: 'B', count: nTies, dia: dt, shape: 'كانة مقفولة بخطاف 135°',
      lenEach: tieLen, total: nTies * tieLen,
      unitW: massPerM(dt), weight: nTies * tieLen * massPerM(dt)
    };
    return { rows: [longRow, tieRow], lap: lap, hook: hook,
             totalWeight: longRow.weight + tieRow.weight,
             steelPerM3: (longRow.weight + tieRow.weight) / (sec.b * sec.h * lu / 1e9) };
  }


  /* ============================================================
     تحقق من قطاع وتسليح محددين تحت أحمال محددة (بدون إعادة تصميم)
     ============================================================ */
  function checkLayout(inp, sec, code) {
    var b = inp.b, h = inp.h, fy = inp.fy, fcu = inp.fcu;
    var Pu = inp.Pu * 1000, Mux = inp.Mux * 1e6, Muy = inp.Muy * 1e6, Ag = b * h;
    if (code === 'ACI') {
      var fc = inp.fcp || 0.8 * fcu, mat = matACI(fc, fy);
      var Po = 0.85 * fc * (Ag - sec.As) + fy * sec.As, capAx = 0.80 * 0.65 * Po;
      var surf = surface(sec, mat, 15, 30);
      var cap = momentCapacityAt(surf, Pu, { mx: Mux, my: Muy });
      var util = Math.max(Pu / capAx, cap ? Math.hypot(Mux, Muy) / cap.M : 9);
      var steelOk = sec.As >= 0.01 * Ag && sec.As <= 0.08 * Ag;
      return { code: 'ACI', util: util, capAx: capAx, capM: cap ? cap.M : 0,
               reason: !steelOk ? 'steel' : (Pu > capAx ? 'axial' : 'moment'),
               steelOk: steelOk,
               ok: util <= 1.0 && Pu <= capAx && steelOk };
    }
    var eMinX = Math.max(0.05 * h, 20), eMinY = Math.max(0.05 * b, 20);
    var MuxD = Mux > 1e-6 ? Math.max(Mux, Pu * eMinX) : 0;
    var MuyD = Muy > 1e-6 ? Math.max(Muy, Pu * eMinY) : 0;
    if (Mux <= 1e-6 && Muy <= 1e-6) {
      if (h <= b) { MuxD = Pu * eMinX; MuyD = 0; } else { MuyD = Pu * eMinY; MuxD = 0; }
    }
    var etG = Math.max(Pu > 0 ? MuxD / (Pu * h) : 0, Pu > 0 ? MuyD / (Pu * b) : 0);
    var m2 = matECP(fcu, fy, etG);
    var capAx2 = 0.35 * fcu * (Ag - sec.As) + 0.67 * fy * sec.As;
    var surf2 = surface(sec, m2, 15, 30);
    var cap2 = momentCapacityAt(surf2, Pu, { mx: MuxD, my: MuyD });
    var util2 = Math.max(Pu / capAx2, cap2 ? Math.hypot(MuxD, MuyD) / cap2.M : 9);
    var muMax = (inp.colType === 'corner' ? 0.06 : (inp.colType === 'edge' ? 0.05 : 0.04));
    var steelOk2 = sec.As >= 0.008 * Ag && sec.As <= muMax * Ag;
    return { code: 'ECP', util: util2, capAx: capAx2, capM: cap2 ? cap2.M : 0,
             reason: !steelOk2 ? 'steel' : (Pu > capAx2 ? 'axial' : 'moment'),
             steelOk: steelOk2,
             ok: util2 <= 1.0 && Pu <= capAx2 && steelOk2 };
  }

  var api = {
    ES: ES, makeSection: makeSection, surface: surface, momentCapacityAt: momentCapacityAt,
    matACI: matACI, matECP: matECP, phiACI: phiACI, uniaxialCurve: uniaxialCurve,
    aciDesign: aciDesign, ecpDesign: ecpDesign, checkLayout: checkLayout, barSchedule: barSchedule, minClearSpacing: minClearSpacing,
    maxBarSpacing: maxBarSpacing, pointAt: pointAt
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.Engine = api;
})(typeof window !== 'undefined' ? window : globalThis);

/* ============================================================
   واجهة التطبيق: قراءة المدخلات، عرض النتائج، وتوليد شيت الحساب
   ============================================================ */
(function () {
  'use strict';
  var VERSION = '16';
  var E = window.Engine;
  var $ = function (id) { return document.getElementById(id); };

  /* ---------- مساعدات عرض ---------- */
  function num(id) { var v = parseFloat($(id).value); return isFinite(v) ? v : 0; }
  function fmt(x, d) {
    if (x === null || x === undefined || !isFinite(x)) return '—';
    d = (d === undefined) ? 0 : d;
    return Number(x).toLocaleString('en-US', { minimumFractionDigits: d, maximumFractionDigits: d });
  }
  function L(s) { return '<span dir="ltr" style="unicode-bidi:isolate;font-variant-numeric:tabular-nums">' + s + '</span>'; }
  function mm(x) { return L(fmt(x, 0)) + ' مم'; }
  function kN(x) { return L(fmt(x, 0)) + ' kN'; }
  function kNm(x) { return L(fmt(x, 0)) + ' kN·m'; }
  function pct(x, d) { return L(fmt(x * 100, d === undefined ? 2 : d)) + '%'; }
  function ok(b) { return b ? '<span class="pass">✓</span>' : '<span class="fail">✗</span>'; }
  function row(k, v, good) {
    return '<div class="kv"><span class="k">' + k + '</span><span class="v">' + v +
      (good === undefined ? '' : ' ' + ok(good)) + '</span></div>';
  }

  /* ---------- قراءة المدخلات ---------- */
  function readInputs() {
    var kSel = $('k').value;
    var k = kSel === 'custom' ? num('kCustom') : parseFloat(kSel);
    return {
      b: num('b'), h: num('h'), cover: num('cover'), lu: num('lu'),
      Pu: num('Pu'), Mux: num('Mux'), Muy: num('Muy'),
      fcu: num('fcu'), fy: parseFloat($('fy').value),
      barDia: $('barDia').value ? parseFloat($('barDia').value) : null,
      tieDia: $('tieDia').value ? parseFloat($('tieDia').value) : null,
      colType: $('colType').value,
      k: k, braced: $('bracedSeg').querySelector('.on').dataset.v === '1',
      M1M2: parseFloat($('M1M2').value), M1M2x: parseFloat($('M1M2').value),
      M1M2y: parseFloat($('M1M2').value), betaDns: 0
    };
  }

  /* ---------- رسم كارت نتيجة ---------- */
  function cardHTML(res, code) {
    var isECP = code === 'ECP';
    var cls = isECP ? 'ecp' : 'aci';
    var name = isECP ? 'الكود المصري' : 'الكود الأمريكي';
    var ed = isECP ? 'ECP 203-2020' : 'ACI 318-25';
    var lay = res.layout;
    var h = '';
    h += '<div class="code ' + cls + '">';
    h += '<div class="head"><span class="hn">' + (isECP ? '2' : '3') + '</span><span>' + name + '</span><span class="ed">' + ed + '</span></div><div class="body">';
    if (res.failed) {
      h += '<div class="big"><span class="val fail">مش كافي</span>' +
           '<span class="sub">القطاع صغير على الأحمال دي</span></div>';
    } else {
      h += '<div class="big"><span class="val" dir="ltr">' + lay.n + ' Ø' + lay.dia + '</span>' +
           '<span class="sub">' + L('As = ' + fmt(res.As, 0) + ' mm²  ·  μ = ' + fmt(res.mu * 100, 2) + '%') +
           (res.incomplete ? ' · <b>مقاومة القطاع فقط</b>' : '') + '</span></div>';
    }
    h += '<div style="margin-top:8px">';
    h += row('الكانات', L('Ø' + res.tie.dia + ' @ ' + fmt(res.tie.s, 0) + ' mm'), true);
    h += row(isECP ? 'Pu / مقاومة الحمل' : 'Pu / φPn,max',
             L(fmt((res.PuVal || 0) / res.capAx, 2)) + ' من ' + kN(res.capAx / 1000), (res.PuVal || 0) <= res.capAx);
    h += row('العزوم (ثنائي المحور)', L(fmt(res.utilization, 2)) + ' / ' + kNm(res.capM / 1e6),
             res.utilization <= 1.0);
    h += row('حدود الحديد', L('μ = ' + fmt(res.mu * 100, 2) + '%   (' + fmt(res.limits.min / res.Ag * 100, 1) +
             '% – ' + fmt(res.limits.max / res.Ag * 100, 1) + '%)'), res.limits.okMin && res.limits.okMax);
    h += row('التباعد الصافي بين الأسياخ', mm(res.spacing.min), res.spacing.min >= (isECP ? 25 : 40));
    if (isECP) {
      var ax = res.slender.axes[0], ay2 = res.slender.axes[1];
      var gov = (ax.lamT / ax.limT >= ay2.lamT / ay2.limT) ? ax : ay2;
      h += row('النحافة λ = le/t', L(fmt(gov.lamT, 2)) + ' ≤ ' + L(fmt(gov.limT, 0)), !gov.slender);
    } else {
      var a0 = res.slender.axes[0], a1 = res.slender.axes[1];
      var g2 = (a0.lambda / a0.limit >= a1.lambda / a1.limit) ? a0 : a1;
      h += row('النحافة klu/r', L(fmt(g2.lambda, 1)) + ' ≤ ' + L(fmt(g2.limit, 1)), !g2.slender);
    }
    if (res.crossties) {
      h += row('كانة داخلية للتعليق', 'مطلوبة', true);
    }
    h += '</div>';
    if (res.crossties) {
      h += '<div class="note">التباعد بين الأسياخ الوسطانية أكبر من 150مم، فالكود الأمريكي (25.7.2.3) بيطلب ' +
           'كانة داخلية (crosstie) أو تقليل التباعد لتعليقها.</div>';
    }
    if (res.failed) {
      h += '<div class="note bad">القطاع ده مش كافي بالحد الأقصى المسموح من الحديد. كبّر القطاع أو قلّل الحمل، ' +
           'وبعدين احسب تاني.</div>';
    } else if (res.incomplete && !isECP) {
      h += '<div class="note warn">الإطار غير مقيد (بيتحرك جانبيًا): الكود الأمريكي بيطلب تكبير عزوم الانحراف ' +
           'الجانبي δs (بند 6.6.4.6) اللي بيحتاج ΣPu و ΣPc للإطار كله. الحساب هنا للقطاع بس — ' +
           'خد العزوم من تحليل الإطار أو كمّلها بنفسك.</div>';
    } else if (res.slender.slender) {
      h += '<div class="note warn">' + (isECP
        ? 'العمود نحيف حسب جدول (6-7) من الكود المصري: نسبة النحافة أكبر من الحد. الإصدار ده بيحسب المقاومة على القطاع فقط ' +
          'من غير عزوم إضافية، فلازم تدخل العزوم الإضافية (بند 6-4-5) أو تكبّر القطاع.'
        : 'العمود نحيف، فالعزوم اتكبّرت بمعامل δ = ' + L(fmt(res.slender.axes[0].delta, 2)) +
          ' (ACI 318-25 بند 6.6.4.5) قبل التحقق من القطاع.') + '</div>';
    }
    h += '</div></div>';
    return h;
  }


  /* يمنع فصل الرقم عن وحدته عند لف السطر */
  var UNITS = ['kN·m','kN.m','kN','MPa','N·mm²','mm²','مم²','مم','%','×10¹²'];
  function nu(s) {
    if (s === null || s === undefined) return '';
    var t = String(s);
    t = t.replace(/([\d\u0660-\u0669][\d,\.\u0660-\u0669]*)\s*(kN·m|kN\.m|kN|MPa|mm²|مم²|مم|%)/g,
      function (m, num, unit) { return '<span class="nu">' + num + '\u00A0' + unit + '</span>'; });
    return t;
  }

  /* ---------- بناء شيت الحساب ---------- */
  function calcTable(rows) {
    /* نص عادي بدون أي spans + مسافة غير قابلة للكسر بين الرقم ووحدته */
    var br = function (x) {
      var t = String(x || '').replace(/<[^>]+>/g, '').replace(/&nbsp;/g, ' ');
      t = t.replace(/مم²/g, 'mm²').replace(/مم/g, 'mm');
      t = t.replace(/([\d][\d,\.]*)\s+(kN·m|kN|MPa|mm²|%|mm)/g, '$1\u00A0$2');
      return t.replace(/\n/g, '<br>');
    };
    var h = '<div class="steps">';
    rows.forEach(function (r) {
      h += '<div class="step' + (r.bad ? ' bad' : (r.ok ? ' ok' : '')) + '">';
      h += '<div class="st">' + r.step + '</div>';
      h += '<div class="sr"><span class="lb">المعادلة</span><span class="vl f">' + br(r.formula) + '</span></div>';
      h += '<div class="sr"><span class="lb">التعويض</span><span class="vl f">' + br(r.subs) + '</span></div>';
      h += '<div class="sr"><span class="lb">الناتج</span><span class="vl f res">' + br(r.res) + '</span></div>';
      if (r.ref) h += '<div class="sr"><span class="lb">المرجع</span><span class="vl ref">' + r.ref + '</span></div>';
      h += '</div>';
    });
    return h + '</div>';
  }

  function aciSheet(inp, r) {
    var rows = [];
    var Ag = r.Ag, As = r.As, lay = r.layout;
    rows.push({ step: '١ · المواد', formula: "f'c = 0.8 × fcu\nEc = 4700 √f'c",
      subs: "f'c = 0.8 × " + fmt(inp.fcu, 0) + " = " + fmt(r.fc, 1) + " MPa\nEc = 4700 × √" + fmt(r.fc, 1),
      res: "Ec = " + fmt(r.slender.Ec, 0) + " MPa", ref: 'ACI 19.2.2.1' });
    rows.push({ step: '٢ · حدود الحديد', formula: '0.01 Ag ≤ Ast ≤ 0.08 Ag',
      subs: 'Ag = ' + fmt(inp.b, 0) + ' × ' + fmt(inp.h, 0) + ' = ' + fmt(Ag, 0) + ' مم²\n' +
            'Ast = ' + fmt(As, 0) + ' مم²',
      res: pct(r.mu) + ' داخل الحدود', ok: r.limits.okMin && r.limits.okMax, ref: 'ACI 10.6.1.1' });
    rows.push({ step: '٣ · مقاومة الحمل المحوري',
      formula: "Po = 0.85 f'c (Ag − Ast) + fy Ast\nφPn,max = 0.80 φ Po   ,  φ = 0.65",
      subs: "Po = 0.85×" + fmt(r.fc, 1) + "×(" + fmt(Ag, 0) + "−" + fmt(As, 0) + ") + " + fmt(inp.fy, 0) + "×" + fmt(As, 0) + "\n" +
            "φPn,max = 0.80 × 0.65 × " + fmt(r.Po / 1000, 0),
      res: kN(r.capAx / 1000) + ' ≥ ' + kN(inp.Pu), ok: inp.Pu * 1000 <= r.capAx,
      ref: 'ACI 22.4.2.2 / T22.4.2.1 / T21.2.2' });
    var ax = r.slender.axes[0], ay = r.slender.axes[1];
    rows.push({ step: '٤ · النحافة',
      formula: 'r = 0.3 h\nλ = k lu / r\nالحد = ' + (inp.braced ? '34 + 12 (M1/M2) ≤ 40' : '22 (إطار غير مقيد)'),
      subs: 'r = 0.3×' + fmt(inp.h, 0) + ' = ' + fmt(ax.r, 0) + ' مم\n' +
            'λ = ' + fmt(inp.k, 2) + '×' + fmt(inp.lu, 0) + ' / ' + fmt(ax.r, 0) + ' = ' + fmt(ax.lambda, 1) + '\n' +
            (inp.braced ? 'الحد = 34 + 12×(' + fmt(inp.M1M2, 0) + ') = ' + fmt(ax.limit, 0)
                        : 'الحد = 22 (غير مقيد)'),
      res: !inp.braced
        ? 'إطار غير مقيد — غير مكتمل: تكبير عزوم الانحراف (6.6.4.6) محتاج ΣPu و ΣPc للإطار'
        : (ax.slender ? 'نحيف → العزوم اتكبّرت بمعامل δ' : 'لا يلزم تكبير العزوم — مكتمل'),
      ok: !ax.slender && inp.braced, bad: !inp.braced, ref: 'ACI 6.2.5.1 / 6.2.5.2' });
    if (ax.slender) {
      rows.push({ step: '٥ · تكبير العزوم (محور x)',
        formula: 'EI = 0.4 Ec Ig / (1 + βdns)\nPc = π² EI / (k lu)²\nCm = 0.6 − 0.4 M1/M2\nδ = Cm / (1 − Pu / 0.75Pc) ≥ 1\nM2,min = Pu (0.6 + 0.03h)\nMc = δ M2',
        subs: 'Ig = ' + fmt(ax.Ig / 1e12, 4) + '×10¹² مم⁴\nEI = ' + fmt(ax.EI / 1e12, 4) + '×10¹² N·مم²\n' +
              'Pc = ' + kN(ax.Pc / 1000) + '\nCm = ' + fmt(ax.Cm, 3) + '\nM2,min = ' + kNm(ax.M2min / 1e6) +
              '\nM2 = ' + kNm(ax.M2 / 1e6),
        res: 'δ = ' + fmt(ax.delta, 2) + '\nMc = ' + kNm(ax.Mc / 1e6), ok: true,
        ref: 'ACI 6.6.4.4.4 / 6.6.4.4.2 / 6.6.4.5.2-4' });
    }
    rows.push({ step: '٦ · منحنى التفاعل',
      formula: 'εcu = 0.003 ، a = β1 c ، 0.85 f\'c\nحديد مرن-لدن ، φ من جدول 21.2.2\nالمقاومة محسوبة بتوافق الانفعالات',
      subs: 'β1 = ' + fmt(r.mat.beta1, 3) + '\nعدد نقاط المنحنى = ' + (r.surface.length * r.surface[0].pts.length),
      res: 'منحنى كامل ثنائي المحور', ref: 'ACI 22.2.2 / T21.2.2' });
    rows.push({ step: '٧ · التحقق من العزوم',
      formula: 'Md = √(Mux² + Muy²) ≤ Mcap عند Pu',
      subs: 'Md = √(' + fmt(inp.Mux, 0) + '² + ' + fmt(inp.Muy, 0) + '²) = ' + kNm(Math.hypot(inp.Mux, inp.Muy)) + '\n' +
            'Mcap = ' + kNm(r.capM / 1e6),
      res: 'D/C = ' + fmt(r.utilization, 2) + (r.incomplete ? ' — بدون تكبير الانحراف (غير مكتمل)' : ''),
      ok: r.utilization <= 1 && !r.incomplete, bad: r.utilization > 1 || r.incomplete, ref: 'ACI 22.4.1.1' });
    rows.push({ step: '٨ · التسليح المختار',
      formula: 'أسياخ على المحيط بتباعد متساوٍ\nالتباعد الصافي ≥ max(1.5db , 40mm)',
      subs: lay.n + 'Ø' + lay.dia + '  (توزيع ' + lay.nx + '×' + lay.ny + ' على المحيط)\n' +
            'As = ' + fmt(As, 0) + ' مم²\nالتباعد الصافي = ' + fmt(r.spacing.min, 0) + ' مم',
      res: 'μ = ' + pct(r.mu), ok: true, ref: 'ACI 10.7.3.1 / 25.2.1' });
    rows.push({ step: '٩ · الكانات',
      formula: 's ≤ min(16 db , 48 db.tie , أصغر بعد)\nقطر الكانة: 10مم للأسياخ ≤ 32مم',
      subs: 's ≤ min(' + fmt(r.tie.s1, 0) + ' , ' + fmt(r.tie.s2, 0) + ' , ' + fmt(r.tie.s3, 0) + ')',
      res: 'Ø' + r.tie.dia + ' @ ' + fmt(r.tie.s, 0), ok: true, ref: 'ACI 25.7.2.1 / 25.7.2.2' });
    return calcTable(rows);
  }

  function ecpSheet(inp, r) {
    var rows = [];
    var Ag = r.Ag, As = r.As, lay = r.layout;
    rows.push({ step: '١ · معاملات الأمان',
      formula: 'γc = max(1.50 , 1.75 − 0.50 e/t)\nγs = max(1.15 , 1.36 − 0.43 e/t)\nfcd = 0.67 fcu / γc\nfyd = fy / γs',
      subs: 'e/t = ' + fmt(r.etGov, 3) + '\nγc = ' + fmt(r.mat.gc, 3) + ' , γs = ' + fmt(r.mat.gs, 3),
      res: 'fcd = ' + fmt(r.mat.fcd, 2) + ' MPa\nfyd = ' + fmt(r.mat.fyd, 0) + ' MPa', ref: 'ECP 203 §6-4' });
    rows.push({ step: '٢ · الحد الأدنى للانحراف',
      formula: 'e_min = max(0.05 t , 20 mm)\nMmin = Pu × e_min',
      subs: 'e_min,x = ' + fmt(r.eMinX, 0) + ' مم , e_min,y = ' + fmt(r.eMinY, 0) + ' مم\n' +
            'Mux = ' + kNm(r.MuxD / 1e6) + ' , Muy = ' + kNm(r.MuyD / 1e6) +
            (r.eMinAxis ? '\n(الحد الأدنى مطبّق على محور واحد)' : ''),
      res: 'عزوم التصميم جاهزة', ref: 'ECP 203 §6-4' });
    rows.push({ step: '٣ · حدود الحديد',
      formula: 'As ≥ 0.008 Ag\nAs ≤ μmax Ag  (4% داخلي / 5% طرفي / 6% ركني)',
      subs: 'Ag = ' + fmt(Ag, 0) + ' مم²\nAs = ' + fmt(As, 0) + ' مم²\n' +
            'الحد الأقصى = ' + pct(r.muMax, 0) + ' × Ag = ' + fmt(r.limits.max, 0) + ' مم²',
      res: pct(r.mu) + ' داخل الحدود', ok: r.limits.okMin && r.limits.okMax, ref: 'ECP 203 §6-4' });
    rows.push({ step: '٤ · مقاومة الحمل المحوري',
      formula: 'Pu ≤ 0.35 fcu (Ac − As) + 0.67 fy As',
      subs: '= 0.35×' + fmt(inp.fcu, 0) + '×(' + fmt(Ag, 0) + '−' + fmt(As, 0) + ') + 0.67×' + fmt(inp.fy, 0) + '×' + fmt(As, 0),
      res: kN(r.capAx / 1000) + ' ≥ ' + kN(inp.Pu), ok: inp.Pu * 1000 <= r.capAx, ref: 'ECP 203 §6-4' });
    var ax = r.slender.axes[0], ay = r.slender.axes[1];
    rows.push({ step: '٥ · النحافة',
      formula: 'λt = le / t  ,  λi = le / i\nالحدود: مقيد 15 و50 · غير مقيد 10 و35',
      subs: 'le = k lu = ' + fmt(inp.k, 2) + '×' + fmt(inp.lu, 0) + ' = ' + fmt(r.slender.le, 0) + ' مم\n' +
            'λt = ' + fmt(ax.lamT, 2) + '  (الحد ' + ax.limT + ')\nλi = ' + fmt(ax.lamI, 2) + '  (الحد ' + ax.limI + ')',
      res: r.slender.slender
        ? 'عمود نحيف — غير مكتمل: العزوم الإضافية (بند 6-4-5) مش محسوبة'
        : 'عمود قصير — مكتمل',
      ok: !r.slender.slender, bad: r.slender.slender, ref: 'ECP 203 جدول (6-7) / بند 6-4-5' });
    rows.push({ step: '٦ · منحنى التفاعل',
      formula: 'بلوك ضغط 0.8c بجهد 0.67fcu/γc\nحديد fy/γs ، εcu = 0.0035 (فرضية معلنة)\nالمقاومة بتوافق الانفعالات',
      subs: 'fcd = ' + fmt(r.mat.fcd, 2) + ' MPa , fyd = ' + fmt(r.mat.fyd, 0) + ' MPa',
      res: 'منحنى كامل ثنائي المحور', ref: 'ECP 203 §6-4' });
    rows.push({ step: '٧ · التحقق من العزوم',
      formula: 'Md = √(Mux² + Muy²) ≤ Mcap عند Pu',
      subs: 'Md = ' + kNm(Math.hypot(r.MuxD, r.MuyD) / 1e6) + '\nMcap = ' + kNm(r.capM / 1e6),
      res: 'D/C = ' + fmt(r.utilization, 2) + (r.incomplete ? ' — مقاومة القطاع فقط (غير مكتمل)' : ''),
      ok: r.utilization <= 1 && !r.incomplete, bad: r.utilization > 1 || r.incomplete, ref: 'ECP 203 §6-4' });
    rows.push({ step: '٨ · التسليح المختار',
      formula: 'أسياخ على المحيط بتباعد متساوٍ',
      subs: lay.n + 'Ø' + lay.dia + '  (توزيع ' + lay.nx + '×' + lay.ny + ' على المحيط)\nAs = ' + fmt(As, 0) + ' مم²',
      res: 'μ = ' + pct(r.mu), ok: true, ref: 'ECP 203 §6-4' });
    rows.push({ step: '٩ · الكانات',
      formula: 'Ø ≥ 8 مم\ns ≤ min(200 , 15 db , أصغر بعد)\nμst = (Ast × محيط الكانة) / (Ac × s) ≥ 0.0025',
      subs: 's ≤ min(200 , ' + fmt(15 * lay.dia, 0) + ' , ' + fmt(Math.min(inp.b, inp.h), 0) + ')\n' +
            'μst = ' + pct(r.tie.muSt, 3),
      res: 'Ø' + r.tie.dia + ' @ ' + fmt(r.tie.s, 0), ok: r.tie.ok, ref: 'ECP 203 §6-4' });
    return calcTable(rows);
  }

  function sheetHTML(inp, aci, ecp) {
    var now = new Date();
    var stamp = now.toLocaleDateString('en-GB') + ' ' + now.toLocaleTimeString('en-GB', { hour: '2-digit', minute: '2-digit' });
    var h = '<div class="card">';
    h += '<div class="sheet-head"><div><h2>شيت حساب عمود خرساني مسلح</h2>' +
         '<div class="small">ECP 203-2020 و ACI 318-25 — مقارنة جنب لجنب</div></div>' +
         '<div class="meta">' + stamp + '<br>الإصدار ' + VERSION + '</div></div>';
    h += '<div class="sheet-caveat">⚠️ شيت حساب مساعد — لازم يتشيك باليد ويتعتمد من مهندس تصميم مسؤول ' +
         'قبل ما يدخل على الرسومات أو التنفيذ. البرنامج مش بديل عن مراجعة المهندس.</div>';
    h += '<table class="calc"><tbody>';
    h += '<tr><th style="width:22%">القطاع</th><td class="f">' + fmt(inp.b, 0) + ' × ' + fmt(inp.h, 0) + '&nbsp;مم</td>' +
         '<th style="width:22%">الغطاء</th><td class="f">' + fmt(inp.cover, 0) + ' مم</td></tr>';
    h += '<tr><th>الأحمال</th><td class="f">Pu = ' + fmt(inp.Pu, 0) + ' kN , Mux = ' + fmt(inp.Mux, 0) +
         ' , Muy = ' + fmt(inp.Muy, 0) + ' kN·m</td>' +
         '<th>المواد</th><td class="f">fcu = ' + fmt(inp.fcu, 0) + ' MPa , fy = ' + fmt(inp.fy, 0) + ' MPa</td></tr>';
    if (ET.applied) {
      h += '<tr><th>مصدر الأحمال</th><td class="f" colspan="3">ETABS — عمود ' + ET.applied.col +
           ' · تركيبة ' + ET.applied.combo + ' · Station ' + fmt(ET.applied.sta, 0) +
           ' (ربط المحاور: ' + (ET.applied.map === 'M3x' ? 'M3 ← Mux , M2 ← Muy' : 'M2 ← Mux , M3 ← Muy') + ')</td></tr>';
    }
    h += '<tr><th>الطول والطرفين</th><td class="f">lu = ' + fmt(inp.lu, 0) + ' مم , k = ' + fmt(inp.k, 2) +
         ' , ' + (inp.braced ? 'مقيد جانبيًا' : 'غير مقيد') + '</td>' +
         '<th>الأسياخ</th><td class="f">' + (inp.barDia ? 'Ø' + inp.barDia : 'اختيار تلقائي') + '</td></tr>';
    h += '</tbody></table>';

    h += '<div class="sec-title">أولًا: الكود المصري ECP 203-2020</div>';
    if (ecp.incomplete) {
      h += '<div class="note bad">تنبيه: العمود نحيف حسب جدول (6-7). الأرقام اللي تحت هي مقاومة القطاع بس ' +
           '(من غير العزوم الإضافية). التصميم مش مكتمل على الكود المصري — لازم تدخل العزوم الإضافية (بند 6-4-5) ' +
           'أو تكبّر القطاع لحد ما العمود يبقى قصير.</div>';
    }
    h += ecpSheet(inp, ecp);
    h += '<div class="small">النتيجة: <b>' + ecp.layout.n + 'Ø' + ecp.layout.dia + '</b> (As = ' + fmt(ecp.As, 0) +
         ' مم² , μ = ' + pct(ecp.mu) + ') — كانات Ø' + ecp.tie.dia + ' @ ' + fmt(ecp.tie.s, 0) +
         ' — D/C = ' + fmt(ecp.utilization, 2) + (ecp.incomplete ? ' — <b>غير مكتمل (نحافة)</b>' : '') + '</div>';

    h += '<div class="sec-title aci pagebreak">ثانيًا: الكود الأمريكي ACI 318-25</div>';
    if (aci.incomplete) {
      h += '<div class="note bad">تنبيه: الإطار غير مقيد (بيتحرك جانبيًا). الكود الأمريكي بيطلب تكبير عزوم ' +
           'الانحراف الجانبي δs (بند 6.6.4.6) اللي بيحتاج ΣPu و ΣPc للإطار كله. الأرقام اللي تحت مقاومة القطاع بس ' +
           '— التصميم غير مكتمل.</div>';
    }
    h += aciSheet(inp, aci);
    h += '<div class="small">النتيجة: <b>' + aci.layout.n + 'Ø' + aci.layout.dia + '</b> (As = ' + fmt(aci.As, 0) +
         ' مم² , μ = ' + pct(aci.mu) + ') — كانات Ø' + aci.tie.dia + ' @ ' + fmt(aci.tie.s, 0) +
         ' — D/C = ' + fmt(aci.utilization, 2) + (aci.incomplete ? ' — <b>غير مكتمل (إطار غير مقيد)</b>' : '') + '</div>';

    h += '<div class="sec-title">الفروق بين الكودين في الحالة دي</div>';
    h += '<table class="calc"><thead><tr><th>البند</th><th>ECP 203-2020</th><th>ACI 318-25</th></tr></thead><tbody>';
    h += '<tr><td>مقاومة الخرسانة المستخدمة</td><td class="f">fcd = 0.67 fcu/γc = ' + fmt(ecp.mat.fcd, 2) +
         ' MPa</td><td class="f">0.85 f\'c = ' + fmt(0.85 * aci.fc, 2) + ' MPa</td></tr>';
    h += '<tr><td>إجهاد الحديد التصميمي</td><td class="f">fyd = fy/γs = ' + fmt(ecp.mat.fyd, 0) +
         ' MPa</td><td class="f">fy = ' + fmt(inp.fy, 0) + ' MPa × φ</td></tr>';
    h += '<tr><td>معامل تخفيض المقاومة</td><td class="f">داخل γc و γs</td><td class="f">φ = 0.65 (انضغاط) → 0.90 (شد)</td></tr>';
    h += '<tr><td>أقصى حمل محوري تصميمي</td><td class="f">' + fmt(ecp.capAx / 1000, 0) + ' kN</td><td class="f">' +
         fmt(aci.capAx / 1000, 0) + ' kN</td></tr>';
    h += '<tr><td>التسليح المطلوب</td><td class="f">' + ecp.layout.n + 'Ø' + ecp.layout.dia + ' = ' + fmt(ecp.As, 0) +
         ' مم²</td><td class="f">' + aci.layout.n + 'Ø' + aci.layout.dia + ' = ' + fmt(aci.As, 0) + ' مم²</td></tr>';
    h += '<tr><td>الكانات</td><td class="f">Ø' + ecp.tie.dia + ' @ ' + fmt(ecp.tie.s, 0) + '</td><td class="f">Ø' +
         aci.tie.dia + ' @ ' + fmt(aci.tie.s, 0) + '</td></tr>';
    h += '</tbody></table>';

    h += '<div class="sec-title pagebreak">ملحق: تفاصيل التسليح (قطاع + جدول أسياخ)</div>';
    [['الكود المصري ECP 203-2020', ecp, 'ECP'], ['الكود الأمريكي ACI 318-25', aci, 'ACI']].forEach(function (row) {
      var rr = row[1];
      if (rr.failed) return;
      var sch2 = E.barSchedule(rr.layout, rr.tie, inp.lu, {});
      h += '<div class="det-block"><div class="det-title">' + row[0] + ' — ' + rr.layout.n + ' Ø' + rr.layout.dia +
           ' , كانات Ø' + rr.tie.dia + ' @ ' + fmt(rr.tie.s, 0) + '</div>';
      h += '<div class="det-dwg">' + sectionSVG(rr.layout, rr.tie,
           'COLUMN SECTION  ' + inp.b + 'x' + inp.h + '  -  ' + row[2],
           { incomplete: !!rr.incomplete, code: row[2] }) + '</div>';
      h += '<div class="det-flag' + (rr.incomplete ? ' bad' : '') + '">' +
           (rr.incomplete ? 'غير مكتمل — الفحص ناقص، مش للتنفيذ' : 'شيت مساعد — مش للتنفيذ') +
           ' · PRELIMINARY - NOT FOR CONSTRUCTION</div>';
      h += schedHTML(sch2);
      h += '<div class="small">إجمالي ' + fmt(sch2.totalWeight, 1) + ' كجم — ' + fmt(sch2.steelPerM3, 0) +
           ' كجم/م³. طول السيخ = ارتفاع الدور + ' + sch2.lap + 'db تراكب (فرضية)، الكانة = محيط + خطافين ' +
           sch2.hook + 'db.</div></div>';
    });
    h += '<div class="note warn">شيت مساعد للمراجعة، مش بديل عن مراجعة مهندس. الفرضيات المكتوبة (زي εcu في الكود المصري ' +
         'وتحويل fcu إلى f\'c) لازم تتشيك على نسخة الكود المعتمدة عندك قبل أي اعتماد.</div>';
    h += '<details class="src"><summary>المصادر والبنود المستخدمة</summary><div class="in">' +
         '<b>ACI 318-25</b>: 6.2.5 (النحافة)، 6.6.4.4 و6.6.4.5 (تكبير العزوم)، 10.6.1 (حدود الحديد)، 10.7.3 (عدد الأسياخ)، ' +
         '19.2.2 (Ec)، 21.2.2 (φ)، 22.2.2 (εcu و β1)، 22.4.2 (Po و 0.80φPo)، 25.2.1 و25.7.2 (التباعد والكانات).<br>' +
         '<b>ECP 203-2020</b>: §6-4 (تصميم الأعمدة: معادلة الحمل المحوري 0.35/0.67، حدود الحديد، الكانات)، ' +
         '§6-4-5 وجدول (6-7) (الأعمدة النحيفة).<br>' +
         '<b>التحقق</b>: منحنى التفاعل بيتطابق مع مثال StructurePoint المنشور لعمود 16×16 بوصة (فرق أقل من 1%)، ' +
         'ومعادلة الحمل المحوري المصرية بتتطابق مع المثال المحلول في محاضرات الكود المصري (فرق أقل من 1%).<br>' +
         '</div></details>';
    h += '</div>';
    return h;
  }


  /* ============================================================
     تفاصيل التسليح: رسم القطاع (SVG) + DXF + PNG + جدول الأسياخ
     ============================================================ */
  function geom(sec, tie) {
    var b = sec.b, h = sec.h, cover = sec.cover, db = sec.dia, dt = tie.dia;
    var ML = 105, MR = 190, MT = 78, MB = 152;
    var g = { b: b, h: h, cover: cover, db: db, dt: dt,
              x0: ML, y0: MT, W: b + ML + MR, H: h + MT + MB,
              bars: sec.bars.map(function (p) { return { x: ML + p.x, y: MT + (h - p.y), A: p.A }; }),
              tieRect: { x: ML + cover + dt / 2, y: MT + cover + dt / 2,
                         w: b - 2 * cover - dt, h: h - 2 * cover - dt } };
    return g;
  }

  function sectionSVG(sec, tie, title, meta) {
    var g = geom(sec, tie);
    meta = meta || {};
    var f = 'font-family="Arial,Helvetica,sans-serif"';
    var s = [];
    s.push('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' + g.W + ' ' + g.H +
           '" width="100%" direction="ltr" style="max-width:620px;background:#fff;direction:ltr">');
    s.push('<rect x="0" y="0" width="' + g.W + '" height="' + g.H + '" fill="#ffffff"/>');
    s.push('<text x="' + (g.W / 2) + '" y="30" text-anchor="middle" ' + f +
           ' font-size="14" font-weight="bold" fill="#111">' + title + '</text>');
    /* الخرسانة */
    s.push('<rect x="' + g.x0 + '" y="' + g.y0 + '" width="' + g.b + '" height="' + g.h +
           '" fill="#f8fafc" stroke="#111" stroke-width="1.6"/>');
    /* الكانة */
    s.push('<rect x="' + g.tieRect.x + '" y="' + g.tieRect.y + '" width="' + g.tieRect.w +
           '" height="' + g.tieRect.h + '" fill="none" stroke="#0f766e" stroke-width="1.2"/>');
    /* الأسياخ */
    g.bars.forEach(function (p) {
      s.push('<circle cx="' + p.x.toFixed(1) + '" cy="' + p.y.toFixed(1) + '" r="' + Math.max(g.db / 2, 4).toFixed(1) +
             '" fill="#111"/>');
    });
    /* بعد b أسفل القطاع */
    var dimY = g.y0 + g.h + 46;
    s.push('<line x1="' + g.x0 + '" y1="' + dimY + '" x2="' + (g.x0 + g.b) + '" y2="' + dimY +
           '" stroke="#111" stroke-width="0.8"/>');
    s.push('<line x1="' + g.x0 + '" y1="' + (dimY - 9) + '" x2="' + g.x0 + '" y2="' + (dimY + 9) + '" stroke="#111" stroke-width="0.8"/>');
    s.push('<line x1="' + (g.x0 + g.b) + '" y1="' + (dimY - 9) + '" x2="' + (g.x0 + g.b) + '" y2="' + (dimY + 9) + '" stroke="#111" stroke-width="0.8"/>');
    s.push('<text x="' + (g.x0 + g.b / 2) + '" y="' + (dimY + 26) + '" text-anchor="middle" ' + f +
           ' font-size="13" fill="#111">b = ' + g.b + '</text>');
    /* بعد h على الشمال */
    var dimX = g.x0 - 46;
    s.push('<line x1="' + dimX + '" y1="' + g.y0 + '" x2="' + dimX + '" y2="' + (g.y0 + g.h) + '" stroke="#111" stroke-width="0.8"/>');
    s.push('<line x1="' + (dimX - 9) + '" y1="' + g.y0 + '" x2="' + (dimX + 9) + '" y2="' + g.y0 + '" stroke="#111" stroke-width="0.8"/>');
    s.push('<line x1="' + (dimX - 9) + '" y1="' + (g.y0 + g.h) + '" x2="' + (dimX + 9) + '" y2="' + (g.y0 + g.h) + '" stroke="#111" stroke-width="0.8"/>');
    s.push('<text x="' + (dimX - 14) + '" y="' + (g.y0 + g.h / 2) + '" text-anchor="middle" ' + f +
           ' font-size="13" fill="#111" transform="rotate(-90 ' + (dimX - 14) + ' ' + (g.y0 + g.h / 2) + ')">h = ' + g.h + '</text>');
    /* بيانات على اليمين مع خطوط دلالة */
    var lx = g.x0 + g.b + 26, ly = g.y0 + 18;
    function callout(yText, str, color, bold, size) {
      s.push('<line x1="' + (g.x0 + g.b) + '" y1="' + yText + '" x2="' + (lx - 6) + '" y2="' + yText +
             '" stroke="#bbb" stroke-width="0.6"/>');
      s.push('<text x="' + lx + '" y="' + (yText + 4) + '" ' + f + ' font-size="' + (size || 12.5) + '"' +
             (bold ? ' font-weight="bold"' : '') + ' fill="' + color + '">' + str + '</text>');
    }
    callout(ly, sec.n + ' Ø' + sec.dia, '#111', true, 14);
    callout(ly + 24, 'Ø' + tie.dia + ' @ ' + tie.s, '#0f766e', true, 13);
    callout(ly + 46, 'cover = ' + g.cover, '#444', false, 11.5);
    callout(ly + 64, 'As = ' + fmt(sec.As, 0) + ' mm²', '#444', false, 11.5);
    callout(ly + 82, 'b × h = ' + g.b + ' × ' + g.h, '#444', false, 11.5);
    /* إطار الرسم + لافتة تنبيه جوّه الإطار */
    s.push('<rect x="2" y="2" width="' + (g.W - 4) + '" height="' + (g.H - 4) +
           '" fill="none" stroke="#111" stroke-width="1.4"/>');
    s.push('<line x1="2" y1="' + (g.H - 62) + '" x2="' + (g.W - 2) + '" y2="' + (g.H - 62) +
           '" stroke="#111" stroke-width="0.8"/>');
    var cx = g.W / 2;
    var y1 = g.H - 46, y2 = g.H - 28, y3 = g.H - 11;
    if (meta.incomplete) {
      s.push('<text x="' + cx + '" y="' + y1 + '" text-anchor="middle" direction="rtl" ' + f +
             ' font-size="12.5" font-weight="bold" fill="#b91c1c">' +
             'غير مكتمل — الفحص مش كامل، مينفعش يتنفّذ على كده</text>');
      s.push('<text x="' + cx + '" y="' + y2 + '" text-anchor="middle" direction="rtl" ' + f +
             ' font-size="12" fill="#111">شيت مساعد — لازم مراجعة مهندس قبل التنفيذ</text>');
      s.push('<text x="' + cx + '" y="' + y3 + '" text-anchor="middle" ' + f +
             ' font-size="10" fill="#333">INCOMPLETE CHECK - NOT FOR CONSTRUCTION - ENGINEER MUST REVIEW</text>');
    } else {
      s.push('<text x="' + cx + '" y="' + y2 + '" text-anchor="middle" direction="rtl" ' + f +
             ' font-size="12.5" font-weight="bold" fill="#111">شيت مساعد — لازم مراجعة مهندس قبل التنفيذ</text>');
      s.push('<text x="' + cx + '" y="' + y3 + '" text-anchor="middle" ' + f +
             ' font-size="10.5" fill="#333">PRELIMINARY - NOT FOR CONSTRUCTION - ENGINEER MUST REVIEW</text>');
    }
    s.push('</svg>');
    return s.join('');
  }

  /* ---------- DXF (R12 ASCII) ---------- */
  function sectionDXF(sec, tie, title, meta) {
    var g = geom(sec, tie);
    meta = meta || {};
    var L = [];
    function line(x1, y1, x2, y2, layer) {
      L.push('0\nLINE\n8\n' + layer + '\n10\n' + x1.toFixed(2) + '\n20\n' + (g.H - y1).toFixed(2) +
             '\n11\n' + x2.toFixed(2) + '\n21\n' + (g.H - y2).toFixed(2));
    }
    function circle(x, y, r, layer) {
      L.push('0\nCIRCLE\n8\n' + layer + '\n10\n' + x.toFixed(2) + '\n20\n' + (g.H - y).toFixed(2) + '\n40\n' + r.toFixed(2));
    }
    function text(x, y, hh, str, layer) {
      L.push('0\nTEXT\n8\n' + layer + '\n10\n' + x.toFixed(2) + '\n20\n' + (g.H - y).toFixed(2) +
             '\n40\n' + hh + '\n1\n' + str);
    }
    /* الخرسانة */
    line(g.x0, g.y0, g.x0 + g.b, g.y0, 'SECTION');
    line(g.x0 + g.b, g.y0, g.x0 + g.b, g.y0 + g.h, 'SECTION');
    line(g.x0 + g.b, g.y0 + g.h, g.x0, g.y0 + g.h, 'SECTION');
    line(g.x0, g.y0 + g.h, g.x0, g.y0, 'SECTION');
    /* الكانة */
    var t = g.tieRect;
    line(t.x, t.y, t.x + t.w, t.y, 'TIES');
    line(t.x + t.w, t.y, t.x + t.w, t.y + t.h, 'TIES');
    line(t.x + t.w, t.y + t.h, t.x, t.y + t.h, 'TIES');
    line(t.x, t.y + t.h, t.x, t.y, 'TIES');
    /* الأسياخ */
    g.bars.forEach(function (p) { circle(p.x, p.y, Math.max(g.db / 2, 4), 'BARS'); });
    /* خطوط الأبعاد: b أسفل، h على الشمال */
    var dimY = g.y0 + g.h + 46;
    line(g.x0, dimY, g.x0 + g.b, dimY, 'DIM');
    line(g.x0, dimY - 9, g.x0, dimY + 9, 'DIM');
    line(g.x0 + g.b, dimY - 9, g.x0 + g.b, dimY + 9, 'DIM');
    line(g.x0, g.y0 + g.h, g.x0, dimY + 9, 'DIM');
    line(g.x0 + g.b, g.y0 + g.h, g.x0 + g.b, dimY + 9, 'DIM');
    text(g.x0 + g.b / 2 - 22, dimY + 26, 12, 'b = ' + g.b, 'TEXT');
    var dimX = g.x0 - 46;
    line(dimX, g.y0, dimX, g.y0 + g.h, 'DIM');
    line(dimX - 9, g.y0, dimX + 9, g.y0, 'DIM');
    line(dimX - 9, g.y0 + g.h, dimX + 9, g.y0 + g.h, 'DIM');
    line(g.x0, g.y0, dimX - 9, g.y0, 'DIM');
    line(g.x0, g.y0 + g.h, dimX - 9, g.y0 + g.h, 'DIM');
    text(dimX - 24, g.y0 + g.h / 2, 12, 'h = ' + g.h, 'TEXT');
    /* بيانات التسليح مع خطوط دلالة */
    var lx = g.x0 + g.b + 26, ly = g.y0 + 18;
    function callout(y, str, hh) {
      line(g.x0 + g.b, y, lx - 6, y, 'DIM');
      text(lx, y + 4, hh, str, 'TEXT');
    }
    callout(ly, sec.n + ' D' + sec.dia, 13);
    callout(ly + 24, 'D' + tie.dia + ' @ ' + tie.s, 12);
    callout(ly + 44, 'cover = ' + g.cover, 10);
    callout(ly + 62, 'As = ' + fmt(sec.As, 0) + ' mm2', 10);
    callout(ly + 80, 'b x h = ' + g.b + ' x ' + g.h, 10);
    text(g.x0, 24, 14, title, 'TEXT');
    /* إطار + لافتة تنبيه باللاتيني (DXF R12 مابيشيلش عربي) */
    line(2, 2, g.W - 2, 2, 'FRAME');
    line(g.W - 2, 2, g.W - 2, g.H - 2, 'FRAME');
    line(g.W - 2, g.H - 2, 2, g.H - 2, 'FRAME');
    line(2, g.H - 2, 2, 2, 'FRAME');
    line(2, g.H - 62, g.W - 2, g.H - 62, 'FRAME');
    text(g.W / 2 - 150, g.H - 42, 12,
         meta.incomplete ? 'INCOMPLETE CHECK - NOT FOR CONSTRUCTION' : 'PRELIMINARY - NOT FOR CONSTRUCTION', 'TEXT');
    text(g.W / 2 - 150, g.H - 22, 10, 'DESIGN AID - ENGINEER MUST REVIEW', 'TEXT');

    /* الهيدر + الجداول: وحدات مم + طبقات معرّفة، عشان الملف يفتح نضيف في أوتوكاد وريفيت */
    var layers = [['SECTION', 7], ['TIES', 4], ['BARS', 1], ['DIM', 8], ['TEXT', 3], ['FRAME', 7]];
    var head = '0\nSECTION\n2\nHEADER\n9\n$ACADVER\n1\nAC1009\n9\n$INSUNITS\n70\n4\n' +
               '9\n$MEASUREMENT\n70\n1\n9\n$EXTMIN\n10\n0.0\n20\n0.0\n30\n0.0\n' +
               '9\n$EXTMAX\n10\n' + g.W.toFixed(2) + '\n20\n' + g.H.toFixed(2) + '\n30\n0.0\n0\nENDSEC\n';
    var tables = '0\nSECTION\n2\nTABLES\n0\nTABLE\n2\nLTYPE\n70\n1\n0\nLTYPE\n2\nCONTINUOUS\n' +
                 '70\n0\n3\nSolid line\n72\n65\n73\n0\n40\n0.00\n0\nENDTAB\n';
    tables += '0\nTABLE\n2\nLAYER\n70\n' + layers.length + '\n';
    layers.forEach(function (ly2) {
      tables += '0\nLAYER\n2\n' + ly2[0] + '\n70\n0\n62\n' + ly2[1] + '\n6\nCONTINUOUS\n';
    });
    tables += '0\nENDTAB\n0\nENDSEC\n';
    return head + tables + '0\nSECTION\n2\nENTITIES\n' + L.join('\n') + '\n0\nENDSEC\n0\nEOF\n';
  }

  /* ---------- تنزيل ملف ---------- */
  function download(name, mime, data) {
    var blob = (data instanceof Blob) ? data : new Blob([data], { type: mime });
    var url = URL.createObjectURL(blob);
    var a = document.createElement('a');
    a.href = url; a.download = name;
    document.body.appendChild(a); a.click();
    setTimeout(function () { URL.revokeObjectURL(url); a.remove(); }, 1500);
  }

  function svgToPng(svgText, wmm, hmm, name) {
    var img = new Image();
    var svg64 = 'data:image/svg+xml;base64,' + btoa(unescape(encodeURIComponent(svgText)));
    img.onload = function () {
      var c = document.createElement('canvas');
      var scale = 6;   /* ~6 px لكل مم */
      c.width = Math.round(wmm * scale); c.height = Math.round(hmm * scale);
      var ctx = c.getContext('2d');
      ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, c.width, c.height);
      ctx.drawImage(img, 0, 0, c.width, c.height);
      c.toBlob(function (b) { download(name, 'image/png', b); }, 'image/png');
    };
    img.onerror = function () { alert('مش عارف أحوّل الرسم لصورة — نزّل الـ SVG بدلها'); };
    img.src = svg64;
  }

  function schedHTML(sch) {
    var cols = [['العلامة', 'mark'], ['العدد', 'count'], ['القطر (مم)', 'dia'], ['الشكل', 'shape'],
                ['الطول/سيخ (م)', 'len'], ['الوزن الكلي (كجم)', 'wt']];
    var h = '<div class="schgrid">';
    cols.forEach(function (c) { h += '<div class="sgh">' + c[0] + '</div>'; });
    sch.rows.forEach(function (r) {
      h += '<div class="sgc m" data-l="العلامة">' + r.mark + '</div>' +
           '<div class="sgc f" data-l="العدد">' + r.count + '</div>' +
           '<div class="sgc f" data-l="القطر (مم)">' + r.dia + '</div>' +
           '<div class="sgc" data-l="الشكل">' + r.shape + '</div>' +
           '<div class="sgc f" data-l="الطول/سيخ (م)">' + fmt(r.lenEach, 2) + '</div>' +
           '<div class="sgc f" data-l="الوزن الكلي (كجم)">' + fmt(r.weight, 1) + '</div>';
    });
    return h + '</div>';
  }

  /* ---------- كارت تفاصيل التسليح ---------- */
  function detailsHTML(state) {
    var code = state.detailCode;
    var r = code === 'ECP' ? state.ecp : state.aci;
    var inp = state.inp;
    if (!r) return '';
    if (r.failed) {
      return '<section class="card" id="details"><h2><span class="n">4</span> تفاصيل التسليح</h2>' +
        '<div class="note bad"><b>مفيش تصدير للكود ده.</b> القطاع مش كافي على الأحمال دي بالحد الأقصى ' +
        'المسموح من الحديد، فمفيش تسليح يتعرض ولا يتنزّل. كبّر القطاع أو قلّل الحمل واحسب تاني.</div></section>';
    }
    var tie = r.tie, sec = r.layout;
    var sch = E.barSchedule(sec, tie, inp.lu, {});
    var g = geom(sec, tie);
    var title = 'COLUMN SECTION  ' + inp.b + 'x' + inp.h + '  -  ' + (code === 'ECP' ? 'ECP 203' : 'ACI 318');
    var meta = { incomplete: !!r.incomplete, code: code };
    var h = '<section class="card" id="details">';
    h += '<h2><span class="n">4</span> تفاصيل التسليح</h2>';
    h += '<div class="seg" id="detailSeg" style="max-width:320px">' +
         '<button type="button" class="' + (code === 'ECP' ? 'on' : '') + '" data-v="ECP">ECP 203</button>' +
         '<button type="button" class="' + (code === 'ACI' ? 'on' : '') + '" data-v="ACI">ACI 318</button></div>';
    h += '<div class="detail-wrap">';
    h += '<div class="dwg">' + sectionSVG(sec, tie, title, meta) + '<div class="det-cap">قطاع في العمود — الأبعاد والأقطار بالمم، الكانة Ø' + tie.dia + ' @ ' + fmt(tie.s, 0) + ' مم، الغطاء ' + inp.cover + ' مم.</div></div>';
    h += '<div class="sch">';
    h += schedHTML(sch);
    h += '<div class="kv"><span class="k">إجمالي وزن الحديد</span><span class="v">' + L(fmt(sch.totalWeight, 1)) + ' كجم</span></div>';
    h += '<div class="kv"><span class="k">الحديد لكل م³</span><span class="v">' + L(fmt(sch.steelPerM3, 0)) + ' كجم/م³</span></div>';
    h += '<div class="note">طول السيخ = ارتفاع الدور + وصلة تراكب ' + sch.lap + 'db (فرضية معلنة، عدّلها لو عندك غير كده). ' +
         'طول الكانة = محيطها + خطافين ' + sch.hook + 'db.</div>';
    h += '<div class="actions" style="margin-top:10px">' +
         '<button type="button" class="btn" id="dlSvg">SVG</button>' +
         '<button type="button" class="btn ghost" id="dlPng">PNG</button>' +
         '<button type="button" class="btn ghost" id="dlDxf">DXF</button></div>';
    h += '<div class="small" style="margin-top:6px">ملف DXF بوحدات مم، وفيه طبقات SECTION و TIES و BARS و DIM و TEXT، ويفتح في أوتوكاد وريفيت.</div>';
    h += '</div></div></section>';
    /* خزّن البيانات للتنزيل */
    detailsHTML.data = { sec: sec, tie: tie, g: g, title: title, code: code, meta: meta };
    return h;
  }

  /* ---------- تنفيذ الحساب ---------- */
  var last = null;
  function calculate(keepDetail) {
    var inp = readInputs();
    if (!inp.b || !inp.h || !inp.Pu) { alert('اكتب القطاع والحمل الأول'); return; }
    var aci = E.aciDesign(Object.assign({}, inp, { code: 'ACI' }));
    var ecp = E.ecpDesign(Object.assign({}, inp, { code: 'ECP' }));
    aci.PuVal = inp.Pu * 1000; ecp.PuVal = inp.Pu * 1000;
    var detailCode = (keepDetail && last && last.detailCode) ? last.detailCode : 'ECP';
    last = { inp: inp, aci: aci, ecp: ecp, detailCode: detailCode };
    var box = $('results');
    box.innerHTML = cardHTML(ecp, 'ECP') + cardHTML(aci, 'ACI');
    box.hidden = false;
    renderDetails();
    var sheet = $('sheet');
    sheet.innerHTML = sheetHTML(inp, aci, ecp);
    sheet.hidden = false;
    if (!keepDetail) box.scrollIntoView({ behavior: 'smooth', block: 'start' });
  }

  function renderDetails() {
    var wrap = $('detailsWrap');
    if (!wrap || !last) return;
    var html = detailsHTML(last);
    if (!html) { wrap.innerHTML = ''; wrap.hidden = true; return; }
    wrap.innerHTML = html;
    wrap.hidden = false;
    var seg = $('detailSeg');
    if (seg) seg.addEventListener('click', function (ev) {
      var b = ev.target.closest('button'); if (!b) return;
      last.detailCode = b.dataset.v;
      renderDetails();
    });
    if (!$('dlSvg')) return;
    $('dlSvg').addEventListener('click', function () {
      var d = detailsHTML.data;
      download('column-section-' + d.code + '.svg', 'image/svg+xml',
               sectionSVG(d.sec, d.tie, d.title, d.meta));
    });
    $('dlPng').addEventListener('click', function () {
      var d = detailsHTML.data;
      svgToPng(sectionSVG(d.sec, d.tie, d.title, d.meta), d.g.W, d.g.H,
               'column-section-' + d.code + '.png');
    });
    $('dlDxf').addEventListener('click', function () {
      var d = detailsHTML.data;
      download('column-section-' + d.code + '.dxf', 'application/dxf',
               sectionDXF(d.sec, d.tie, d.title, d.meta));
    });
  }

  /* ============================================================
     استيراد أحمال من ETABS — قراءة جدول Element Forces - Columns
     (مفيش API لـ ETABS؛ بنقرا الجدول اللي البرنامج بيصدّره)
     ============================================================ */
  var ET = { rows: [], cols: [], units: null, unitNote: '', map: 'M3x', warnings: [], raw: '' };

  function splitCSV(line, delim) {
    var out = [], cur = '', q = false, i, c;
    for (i = 0; i < line.length; i++) {
      c = line.charAt(i);
      if (q) {
        if (c === '"') {
          if (line.charAt(i + 1) === '"') { cur += '"'; i++; } else { q = false; }
        } else { cur += c; }
      } else if (c === '"') { q = true; }
      else if (c === delim) { out.push(cur); cur = ''; }
      else { cur += c; }
    }
    out.push(cur);
    return out.map(function (s) { return s.trim(); });
  }
  function normH(s) { return String(s || '').toLowerCase().replace(/\s+/g, ' ').trim(); }
  function unitN(u) {
    return String(u || '').toLowerCase().replace(/\s+/g, '').replace(/[·•]/g, '.').replace(/[-–]/g, '.');
  }
  var UF = { 'kn': 1, 'tonf': 9.80665, 'tf': 9.80665, 'kgf': 0.00980665, 'kip': 4.4482216,
             'kips': 4.4482216, 'lbf': 0.0044482216, 'n': 0.001 };
  var UM = { 'kn.m': 1, 'tonf.m': 9.80665, 'tf.m': 9.80665, 'kgf.m': 0.00980665, 'kip.ft': 1.3558179,
             'kip.in': 0.11298483, 'lbf.ft': 0.0013558179, 'n.m': 0.001, 'kn.mm': 0.001,
             'tonf.mm': 0.00980665, 'n.mm': 1e-6 };
  function numOrNull(s) {
    var t = String(s == null ? '' : s).replace(/\s/g, '').replace(/,/g, '');
    if (t === '' || t === '-' || t === '—') return null;
    var v = parseFloat(t);
    return isFinite(v) ? v : null;
  }

  function parseEtabs(text) {
    var lines = String(text).replace(/\r/g, '').split('\n');
    var hi = -1, delim = ',', i, k;
    for (i = 0; i < lines.length && hi < 0; i++) {
      var l = lines[i];
      if (!l || (l.indexOf(',') < 0 && l.indexOf('\t') < 0 && l.indexOf(';') < 0)) continue;
      var cands = [',', '\t', ';'];
      for (k = 0; k < cands.length; k++) {
        var cs = splitCSV(l, cands[k]).map(normH);
        var hits = 0;
        ['p', 'm2', 'm3', 'station'].forEach(function (h) { if (cs.indexOf(h) >= 0) hits++; });
        if (cs.indexOf('outputcase') >= 0 || cs.indexOf('output case') >= 0 ||
            cs.indexOf('load case/combo') >= 0) hits++;
        if (hits >= 4) { hi = i; delim = cands[k]; break; }
      }
    }
    if (hi < 0) {
      return { ok: false, error: 'مش لاقي صف عناوين فيه P و M2 و M3 و Station. صدّر جدول ' +
        'Display > Show Tables > Analysis > Element Forces - Columns (أو انسخه والصقه هنا).' };
    }
    var head = splitCSV(lines[hi], delim).map(normH);
    function idx(names) {
      for (var j = 0; j < head.length; j++) if (names.indexOf(head[j]) >= 0) return j;
      return -1;
    }
    var cStory = idx(['story']), cLabel = idx(['column', 'label', 'unique name', 'uniquename']),
        cCombo = idx(['outputcase', 'output case', 'load case/combo', 'combination']),
        cType = idx(['casetype', 'case type']), cSta = idx(['station']),
        cP = idx(['p']), cM2 = idx(['m2']), cM3 = idx(['m3']);
    if (cP < 0 || cM2 < 0 || cM3 < 0 || cSta < 0) {
      return { ok: false, error: 'الجدول ناقص: لازم يكون فيه أعمدة P و M2 و M3 و Station. اللي لقيتهم: ' +
        splitCSV(lines[hi], delim).join(' · ') };
    }
    /* سطر الوحدات — ETABS بيحطه فوق العناوين، وبعض النسخ بتحطه تحتهم */
    var unitRow = null, unitsAt = -1;
    [hi - 1, hi + 1].forEach(function (cand) {
      if (unitRow || cand < 0 || cand >= lines.length) return;
      var ur = splitCSV(lines[cand], delim), known = 0, nums = 0;
      ur.forEach(function (u) {
        var n = unitN(u);
        if (UF[n] || UM[n]) known++;
        if (/^[-+]?\d/.test(u)) nums++;
      });
      if (known >= 2 && nums === 0) { unitRow = ur; unitsAt = cand; }
    });
    var uP = unitRow ? unitN(unitRow[cP]) : '', uM2 = unitRow ? unitN(unitRow[cM2]) : '',
        uM3 = unitRow ? unitN(unitRow[cM3]) : '';
    var units = { fP: UF[uP] || null, fM2: UM[uM2] || null, fM3: UM[uM3] || null,
                  text: unitRow ? ((unitRow[cP] || '؟') + ' / ' + (unitRow[cM2] || '؟')) : '؟ / ؟' };
    var warnings = [], rows = [], skipped = 0, tension = 0, blank = 0, noLoad = 0;
    var seen = {};
    for (i = hi + 1; i < lines.length; i++) {
      if (i === unitsAt) continue;
      var line = lines[i];
      if (!line || !line.trim()) continue;
      var c2 = splitCSV(line, delim);
      if (/^\s*"?table:/i.test(line) || c2.length < head.length - 1) { skipped++; continue; }
      var P = numOrNull(c2[cP]), M2 = numOrNull(c2[cM2]), M3 = numOrNull(c2[cM3]);
      if (P === null && M2 === null && M3 === null) { noLoad++; continue; }
      if (P === null || M2 === null || M3 === null) blank++;
      var story = cStory >= 0 ? c2[cStory] : '';
      var label = cLabel >= 0 ? c2[cLabel] : '';
      var combo = cCombo >= 0 ? c2[cCombo] : '';
      var ctype = cType >= 0 ? c2[cType] : '';
      var sta = numOrNull(c2[cSta]);
      if (P !== null && P < 0) tension++;
      var key = story + '|' + label + '|' + combo + '|' + sta;
      if (seen[key]) { warnings.push('سطر مكرر: ' + (story ? story + ' / ' : '') + (label || '') +
                       ' — ' + (combo || '') + ' — Station ' + sta); continue; }
      seen[key] = 1;
      rows.push({ story: story, label: label, combo: combo, ctype: ctype, sta: sta,
                  P: P === null ? 0 : P, M2: M2 === null ? 0 : M2, M3: M3 === null ? 0 : M3,
                  blank: (P === null || M2 === null || M3 === null) });
    }
    if (!rows.length) return { ok: false, error: 'مفيش صفوف أحمال مقروءة بعد العناوين.' };
    if (!units.fP || !units.fM2 || !units.fM3) {
      warnings.push('الوحدات مش مقروءة من الملف — اختار الوحدات من القائمة تحت، والتطبيق هيحوّل لـ kN و kN·m.');
    }
    if (blank) warnings.push(blank + ' سطر فيه قيمة فاضية — اتحسبت صفر، راجعهم في ETABS.');
    if (tension) warnings.push(tension + ' سطر فيه P سالب (شد). التصميم هنا للضغط بس، فالأحمال دي بتتقرا كمقدار مطلق — راجعها.');
    if (noLoad) warnings.push(noLoad + ' سطر مفيهوش أي قيمة لـ P أو M2 أو M3 — اتخطى.');
    if (skipped) warnings.push(skipped + ' سطر مش مفهوم واتخطى (عدد خانات مختلف أو عنوان جدول).');
    /* قائمة الأعمدة */
    var cols = [], cmap = {};
    rows.forEach(function (r) {
      var nm = (r.story ? r.story + ' / ' : '') + (r.label || 'عمود بدون اسم');
      if (!cmap[nm]) { cmap[nm] = { name: nm, rows: [] }; cols.push(cmap[nm]); }
      cmap[nm].rows.push(r);
    });
    return { ok: true, rows: rows, cols: cols, units: units, warnings: warnings, head: head };
  }

  function etUnitsSelect(id, label) {
    return '<label class="small" style="display:inline-block;margin:6px 0">' + label + ' ' +
      '<select id="' + id + '"><option value="kn">kN / kN·m</option>' +
      '<option value="tonf">tonf / tonf·m</option><option value="kip">kip / kip·ft</option>' +
      '<option value="kgf">kgf / kgf·m</option></select></label>';
  }

  function etEval(inp, r, map) {
    var Mx = map === 'M3x' ? r.M3 : r.M2;
    var My = map === 'M3x' ? r.M2 : r.M3;
    var base = Object.assign({}, inp, { Pu: Math.abs(r.P), Mux: Math.abs(Mx), Muy: Math.abs(My) });
    var a = E.aciDesign(base), e = E.ecpDesign(base);
    return { ecp: e.failed ? 9 : e.utilization, aci: a.failed ? 9 : a.utilization,
             ecpFail: !!e.failed, aciFail: !!a.failed,
             Mx: Math.abs(Mx), My: Math.abs(My), Pu: Math.abs(r.P) };
  }
  function utilCell(u, fail) {
    if (fail) return '<span class="fail">✗ مش كافي</span>';
    return L(fmt(u, 2));
  }

  function etApplyRow(row, code, ci) {
    var u = etEval(readInputs(), row, ET.map);
    $('Pu').value = Math.round(u.Pu);
    $('Mux').value = Math.round(u.Mx * 10) / 10;
    $('Muy').value = Math.round(u.My * 10) / 10;
    ET.applied = { ci: ci, col: ET.cols[ci].name, combo: row.combo || '—',
                   sta: row.sta === null ? 0 : row.sta, map: ET.map, code: code };
    calculate();
    renderEtabs();
    $('results').scrollIntoView({ behavior: 'smooth', block: 'start' });
  }

  /* تحقق من نفس القطاع والتسليح على كل تركيبات العمود المختار */
  function etVerify(ci) {
    if (!ET.applied || ET.applied.ci !== ci || !last) return null;
    var rows = ET.cols[ci].rows, inp = last.inp;
    var out = { n: rows.length, ECP: { max: -1, row: null, fails: 0, ok: true, reason: 'moment' },
                ACI: { max: -1, row: null, fails: 0, ok: true, reason: 'moment' } };
    rows.forEach(function (r) {
      var Mx = ET.applied.map === 'M3x' ? r.M3 : r.M2;
      var My = ET.applied.map === 'M3x' ? r.M2 : r.M3;
      var base = Object.assign({}, inp, { Pu: Math.abs(r.P), Mux: Math.abs(Mx), Muy: Math.abs(My) });
      [['ECP', last.ecp], ['ACI', last.aci]].forEach(function (pair) {
        var sec = pair[1] && pair[1].layout;
        if (!sec) return;
        var res = E.checkLayout(base, sec, pair[0]);
        var o = out[pair[0]];
        if (res.util > o.max) { o.max = res.util; o.row = r; o.reason = res.reason; }
        if (!res.ok) { o.fails++; o.ok = false; }
      });
    });
    return out;
  }

  function renderEtabs() {
    var box = $('etabsPanel');
    if (!box) return;
    if (!ET.rows.length) { box.hidden = true; box.innerHTML = ''; return; }
    var inp = readInputs();
    var opts = ET.cols.map(function (c, i) { return '<option value="' + i + '">' + c.name + '</option>'; }).join('');
    var ci = ET.selCol || 0;
    var rows = ET.cols[ci].rows.slice();
    var evald = rows.map(function (r) { return { r: r, u: etEval(inp, r, ET.map) }; });
    function key(u, code) {
      var fail = code === 'ecp' ? u.ecpFail : u.aciFail;
      var v = code === 'ecp' ? u.ecp : u.aci;
      return fail ? 100 + u.Pu / 1e6 : v;
    }
    var govE = evald.slice().sort(function (a, b) { return key(b.u, 'ecp') - key(a.u, 'ecp'); })[0];
    var govA = evald.slice().sort(function (a, b) { return key(b.u, 'aci') - key(a.u, 'aci'); })[0];
    var same = (govE.r === govA.r);
    ET.gov = govE; ET.govA = govA;
    var show = evald.slice().sort(function (a, b) {
      return Math.max(b.u.ecp, b.u.aci) - Math.max(a.u.ecp, a.u.aci);
    }).slice(0, 20);
    function tag(e2) {
      var t = '';
      if (e2 === govE) t += ' ← حاكمة ECP';
      if (e2 === govA) t += ' ← حاكمة ACI';
      return t;
    }
    var h = '';
    h += '<div class="kv"><span class="k">الملف اتقري</span><span class="v">' + L(fmt(ET.rows.length, 0)) +
         ' سطر · ' + L(fmt(ET.cols.length, 0)) + ' عمود · وحدات: ' + L(ET.units.text) + '</span></div>';
    h += '<div class="f" style="margin:10px 0"><label for="etCol">العمود</label>' +
         '<select id="etCol">' + opts + '</select></div>';
    h += '<div class="f" style="margin:10px 0"><label for="etMap">ربط المحاور (ETABS ← التطبيق)</label>' +
         '<select id="etMap"><option value="M3x"' + (ET.map === 'M3x' ? ' selected' : '') +
         '>M3 ← Mux (حول المحور القوي) و M2 ← Muy</option>' +
         '<option value="M2x"' + (ET.map === 'M2x' ? ' selected' : '') +
         '>M2 ← Mux (حول المحور الضعيف) و M3 ← Muy</option></select></div>';
    h += '<div class="etgrid">';
    ['التركيبة', 'Station (مم)', 'P (kN)', 'M2 (kN·m)', 'M3 (kN·m)', 'ECP', 'ACI'].forEach(function (t) {
      h += '<div class="sgh">' + t + '</div>';
    });
    show.forEach(function (e2) {
      var g = (e2 === govE || e2 === govA) ? ' govc' : '';
      h += '<div class="sgc' + g + '" data-l="التركيبة">' + (e2.r.combo || '—') + tag(e2) + '</div>' +
           '<div class="sgc f' + g + '" data-l="Station (مم)">' + L(fmt(e2.r.sta === null ? 0 : e2.r.sta, 0)) + '</div>' +
           '<div class="sgc f' + g + '" data-l="P (kN)">' + L(fmt(e2.u.Pu, 0)) + '</div>' +
           '<div class="sgc f' + g + '" data-l="M2 (kN·m)">' + L(fmt(e2.u.My, 0)) + '</div>' +
           '<div class="sgc f' + g + '" data-l="M3 (kN·m)">' + L(fmt(e2.u.Mx, 0)) + '</div>' +
           '<div class="sgc f' + g + '" data-l="ECP">' + utilCell(e2.u.ecp, e2.u.ecpFail) + '</div>' +
           '<div class="sgc f' + g + '" data-l="ACI">' + utilCell(e2.u.aci, e2.u.aciFail) + '</div>';
    });
    h += '</div>';
    if (evald.length > show.length) {
      h += '<div class="small">بيعرض أعلى ' + show.length + ' تركيبة من أصل ' + evald.length + '.</div>';
    }
    function govLine(g, code, key) {
      var failed = key === 'ecp' ? g.u.ecpFail : g.u.aciFail;
      return '<b>' + code + ':</b> الحاكمة <b>' + (g.r.combo || '—') + '</b> عند Station ' +
        L(fmt(g.r.sta === null ? 0 : g.r.sta, 0)) + ' — ' + L('Pu = ' + fmt(g.u.Pu, 0) + ' kN') + ' ، ' +
        L('Mux = ' + fmt(g.u.Mx, 0) + ' kN·m') + ' ، ' + L('Muy = ' + fmt(g.u.My, 0) + ' kN·m') +
        (failed ? ' — <b>القطاع الحالي مش كافي للتركيبة دي</b>'
                : ' — استغلال ' + L(fmt(key === 'ecp' ? g.u.ecp : g.u.aci, 2)));
    }
    h += '<div class="note">' + govLine(govE, 'ECP 203', 'ecp') + '<br>' + govLine(govA, 'ACI 318', 'aci') + '<br>' +
         (same ? 'التركيبة الحاكمة واحدة للكودين.' :
          '<b>الكودين بيختاروا تركيبة مختلفة</b> — كل كود بيتحسب على تركيبته، مش واحدة للاتنين. ' +
          'الترتيب بحساب التصميم لكل تركيبة، مش بأكبر حمل محوري لوحده.') + '</div>';
    h += '<div class="actions" style="margin-top:8px">' +
         '<button type="button" class="btn" id="etApplyE">استخدم حاكمة ECP</button>' +
         '<button type="button" class="btn ghost" id="etApplyA">استخدم حاكمة ACI</button></div>';
    if (ET.applied && ET.applied.ci === ci) {
      var v = etVerify(ci);
      if (v) {
        h += '<div class="note ' + ((v.ECP.ok && v.ACI.ok) ? '' : 'bad') + '"><b>تحقق على كل التركيبات</b> ' +
             '(' + L(fmt(v.n, 0)) + ' تركيبة) بنفس القطاع والتسليح اللي اتحسب:';
        ['ECP', 'ACI'].forEach(function (c) {
          var o = v[c];
          var rr2 = c === 'ECP' ? last.ecp : last.aci;
          var sec = rr2 && rr2.layout;
          h += '<br>' + c + ': تسليح ' + (sec ? (sec.n + ' Ø' + sec.dia) : '—') +
               (rr2 && rr2.failed ? ' (التصميم نفسه مش ناجح بالقطاع الحالي)' : '') + ' — ' +
               (o.reason === 'axial' ? 'حمل محوري أكبر من مقاومة القطاع'
                 : o.reason === 'steel' ? 'التسليح المطلوب بره حدود الكود'
                 : 'أعلى استغلال ' + L(fmt(o.max, 2))) +
               (o.row ? ' في ' + (o.row.combo || '—') + ' (Station ' + L(fmt(o.row.sta === null ? 0 : o.row.sta, 0)) + ')' : '') +
               ' — ' + (o.ok ? '<b style="color:#0f766e">كافي على كل التركيبات</b>'
                             : '<b style="color:#b91c1c">مش كافي في ' + L(fmt(o.fails, 0)) + ' تركيبة</b>');
        });
        h += '<br><span class="small">التسليح المحسوب مبني على التركيبة اللي انت طبّقتها (' + ET.applied.code +
             ': ' + (ET.applied.combo || '—') + '). لو فيه تركيبة تانية أعلى، كبّر القطاع أو التسليح.</span></div>';
      }
    }
    if (ET.warnings.length) {
      h += '<div class="note warn"><b>راجع دي:</b><ul class="tight">' +
           ET.warnings.map(function (w) { return '<li>' + w + '</li>'; }).join('') + '</ul></div>';
    }
    box.innerHTML = h;
    box.hidden = false;
    $('etCol').value = String(ci);
    $('etCol').addEventListener('change', function () { ET.selCol = parseInt(this.value, 10) || 0; renderEtabs(); });
    $('etMap').addEventListener('change', function () { ET.map = this.value; renderEtabs(); });
    $('etApplyE').addEventListener('click', function () { etApplyRow(govE.r, 'ECP', ci); });
    $('etApplyA').addEventListener('click', function () { etApplyRow(govA.r, 'ACI', ci); });
  }

  function loadEtabs(text) {
    var msg = $('etabsMsg');
    var res = parseEtabs(text);
    if (!res.ok) {
      ET = { rows: [], cols: [], units: null, unitNote: '', map: ET.map || 'M3x', warnings: [], raw: '' };
      $('etabsPanel').hidden = true;
      msg.hidden = false;
      msg.className = 'note bad';
      msg.textContent = res.error;
      return;
    }
    ET = { rows: res.rows, cols: res.cols, units: res.units, warnings: res.warnings.slice(), map: ET.map || 'M3x',
           selCol: 0, raw: text, head: res.head };
    msg.hidden = true;
    if (!res.units.fP || !res.units.fM2 || !res.units.fM3) {
      /* وحدات مش معروفة: نعرض اختيار ونعيد التحويل على أساسه */
      var box = $('etabsPanel');
      box.innerHTML = '<div class="note warn">الوحدات مش مقروءة من الملف. اختار الوحدات اللي صدّرت بيها الجدول:</div>' +
        etUnitsSelect('etUnits', 'الوحدات') +
        '<div class="actions"><button type="button" class="btn" id="etUnitsOk">طبّق الوحدات</button></div>';
      box.hidden = false;
      $('etUnitsOk').addEventListener('click', function () {
        var v = $('etUnits').value;
        var f = v === 'tonf' ? 9.80665 : v === 'kip' ? 4.4482216 : v === 'kgf' ? 0.00980665 : 1;
        var fm = v === 'kip' ? 1.3558179 : f;
        ET.rows.forEach(function (r) { r.P *= f; r.M2 *= fm; r.M3 *= fm; });
        ET.units = { fP: 1, fM2: 1, fM3: 1, text: (v === 'tonf' ? 'tonf / tonf·m' : v === 'kip' ? 'kip / kip·ft' :
                     v === 'kgf' ? 'kgf / kgf·m' : 'kN / kN·m') + ' (مختارة يدوي)' };
        renderEtabs();
      });
      return;
    }
    ET.rows.forEach(function (r) { r.P *= res.units.fP; r.M2 *= res.units.fM2; r.M3 *= res.units.fM3; });
    renderEtabs();
  }

  /* ---------- الأحداث ---------- */
  $('etPick').addEventListener('click', function () { $('etFile').click(); });
  $('etFile').addEventListener('change', function () {
    var f = this.files && this.files[0];
    if (!f) return;
    var rd = new FileReader();
    rd.onload = function () { loadEtabs(String(rd.result)); };
    rd.readAsText(f, 'utf-8');
    this.value = '';
  });
  $('etPasteBtn').addEventListener('click', function () {
    var w = $('etPasteWrap');
    w.hidden = !w.hidden;
    if (!w.hidden) $('etPaste').focus();
  });
  $('etParseBtn').addEventListener('click', function () {
    var t = $('etPaste').value.trim();
    if (!t) { alert('الصق الجدول الأول'); return; }
    loadEtabs(t);
  });
  $('calcBtn').addEventListener('click', calculate);
  $('printBtn').addEventListener('click', function () {
    if (!last) calculate();
    setTimeout(function () { window.print(); }, 60);
  });
  $('k').addEventListener('change', function () {
    $('kCustomWrap').hidden = this.value !== 'custom';
  });
  $('bracedSeg').addEventListener('click', function (ev) {
    var b = ev.target.closest('button'); if (!b) return;
    this.querySelectorAll('button').forEach(function (x) { x.classList.remove('on'); });
    b.classList.add('on');
  });
  $('reloadBtn').addEventListener('click', function () { location.reload(true); });

  /* ---------- الإصدار والتحديث ---------- */
  $('ver').textContent = VERSION;
  fetch('version.json', { cache: 'no-store' }).then(function (r) { return r.json(); }).then(function (j) {
    if (j && String(j.version) !== String(VERSION)) $('updateBar').hidden = false;
  }).catch(function () {});
  if ('serviceWorker' in navigator) {
    window.addEventListener('load', function () {
      navigator.serviceWorker.register('sw.js').catch(function () {});
    });
  }

  /* أول حساب تلقائي عشان الصفحة تفتح على نتيجة */
  calculate();
})();
