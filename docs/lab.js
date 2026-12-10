/* Cut the hexagon: a lab of the Sophie Taeuber-Arp problem.
 *
 * The triangular lattice and its shape matching are the Fence Challenge engine
 * (engine/lattice-triangular.js, copied unchanged from fence-challenge, MIT).
 * A cell (i, j, o) points up when o = 0, with corners (i, j), (i+1, j), (i, j+1), and down when
 * o = 1, with corners (i+1, j+1), (i+1, j), (i, j+1); the lattice point (i, j) sits at
 * x = i + j/2, y = j·√3/2. Each cell lies in one strip of each lattice direction: a = j, b = i,
 * c = i + j + o. The hexagon of side n centred at 0 is the set of cells with a, b, c in [−n, n−1],
 * and a convex polyiamond is exactly the set of cells of a box [a0, a1] × [b0, b1] × [c0, c1]:
 * its sides run along the three directions of the lattice.
 */
(function (root) {
  "use strict";

  const LT = typeof module !== "undefined" && module.exports
    ? require("./engine/lattice-triangular.js")
    : root.LatticeTriangular;
  const LTI = LT._internals;
  const H = Math.sqrt(3) / 2;

  // The smallest defect, known exactly for sides 1 to 12 (OEIS A403341, two independent exhaustive
  // searches). For side 13 the search did not finish: nobody knows.
  const OPTIMUM = [null, 2, 4, 3, 4, 3, 4, 4, 4, 5, 4, 3, 2];
  const N_MAX = 13;
  const DIRS = [[1, 0], [0, 1], [-1, 1], [-1, 0], [0, -1], [1, -1]];

  const cellKey = (c) => `${c.i},${c.j},${c.o}`;
  const vKey = (v) => `${v.i},${v.j}`;
  const edgeKey = (u, v) => {
    const a = vKey(u);
    const b = vKey(v);
    return a < b ? `${a}|${b}` : `${b}|${a}`;
  };
  const parseEdge = (e) => e.split("|").map((s) => {
    const [i, j] = s.split(",").map(Number);
    return { i, j };
  });
  const world = (v) => ({ x: v.i + v.j / 2, y: v.j * H });

  function hexCells(n) {
    const out = [];
    for (let j = -n; j < n; j += 1) {
      for (let i = -n; i < n; i += 1) {
        for (let o = 0; o < 2; o += 1) {
          const c = i + j + o;
          if (c >= -n && c <= n - 1) out.push({ i, j, o });
        }
      }
    }
    return out;
  }

  function inside(n, v) {
    return Math.abs(v.i) <= n && Math.abs(v.j) <= n && Math.abs(v.i + v.j) <= n;
  }

  function sharedEdge(c, d) {
    const vd = LTI.cellToLatticeVertices(d);
    const s = LTI.cellToLatticeVertices(c).filter((p) => vd.some((q) => q.i === p.i && q.j === p.j));
    return s.length === 2 ? edgeKey(s[0], s[1]) : null;
  }

  function box(cells) {
    const b = { a0: Infinity, a1: -Infinity, b0: Infinity, b1: -Infinity, c0: Infinity, c1: -Infinity };
    for (const x of cells) {
      const a = x.j;
      const bb = x.i;
      const c = x.i + x.j + x.o;
      if (a < b.a0) b.a0 = a;
      if (a > b.a1) b.a1 = a;
      if (bb < b.b0) b.b0 = bb;
      if (bb > b.b1) b.b1 = bb;
      if (c < b.c0) b.c0 = c;
      if (c > b.c1) b.c1 = c;
    }
    return b;
  }

  // convex polyiamond = the piece fills the box of its three strip ranges
  function isConvex(cells) {
    if (!cells.length) return false;
    const b = box(cells);
    let count = 0;
    for (let a = b.a0; a <= b.a1; a += 1) {
      for (let bb = b.b0; bb <= b.b1; bb += 1) {
        for (let o = 0; o < 2; o += 1) {
          const c = a + bb + o;
          if (c >= b.c0 && c <= b.c1) count += 1;
        }
      }
    }
    return count === cells.length;
  }

  // the thickness of a piece across each lattice direction (to size its label)
  function thickness(cells) {
    const b = box(cells);
    return Math.min(b.a1 - b.a0 + 1, b.b1 - b.b0 + 1, b.c1 - b.c0 + 1) * H;
  }

  function strokeEdges(s) {
    const [di, dj] = DIRS[s.d];
    const out = [];
    let u = { i: s.p.i, j: s.p.j };
    for (let k = 0; k < s.len; k += 1) {
      const v = { i: u.i + di, j: u.j + dj };
      out.push(edgeKey(u, v));
      u = v;
    }
    return out;
  }

  function cutSet(strokes) {
    const set = new Set();
    for (const s of strokes) for (const e of strokeEdges(s)) set.add(e);
    return set;
  }

  function analyse(n, strokes) {
    const cuts = cutSet(strokes);
    const cells = hexCells(n);
    const index = new Map(cells.map((c, k) => [cellKey(c), k]));
    const parent = cells.map((_, k) => k);
    const find = (x) => {
      let r = x;
      while (parent[r] !== r) {
        parent[r] = parent[parent[r]];
        r = parent[r];
      }
      return r;
    };
    const adj = [];
    cells.forEach((c, k) => {
      if (c.o !== 1) return; // every adjacency joins a down cell to an up cell: count it once
      for (const d of LT.cellNeighbors(c)) {
        const m = index.get(cellKey(d));
        if (m === undefined) continue;
        const e = sharedEdge(c, d);
        adj.push({ k, m, e });
        if (!cuts.has(e)) {
          const r = find(k);
          const s = find(m);
          if (r !== s) parent[r] = s;
        }
      }
    });
    const byRoot = new Map();
    cells.forEach((c, k) => {
      const r = find(k);
      if (!byRoot.has(r)) byRoot.set(r, []);
      byRoot.get(r).push(k);
    });
    const regionOf = new Array(cells.length);
    const groups = [...byRoot.values()].sort((x, y) => x[0] - y[0]); // stable order: first cell
    const pieces = groups.map((ks, id) => {
      for (const k of ks) regionOf[k] = id;
      const pc = ks.map((k) => cells[k]);
      return { id, cells: pc, area: pc.length, convex: isConvex(pc), twin: 0 };
    });
    // congruent pieces: the same canonical shape under the 12 symmetries of the lattice
    const byArea = new Map();
    for (const p of pieces) {
      if (!byArea.has(p.area)) byArea.set(p.area, []);
      byArea.get(p.area).push(p);
    }
    let twinClass = 0;
    for (const group of byArea.values()) {
      if (group.length < 2) continue;
      const byShape = new Map();
      for (const p of group) {
        const key = LTI.canonicalizeShape(p.cells).key;
        if (!byShape.has(key)) byShape.set(key, []);
        byShape.get(key).push(p);
      }
      for (const same of byShape.values()) {
        if (same.length < 2) continue;
        twinClass += 1;
        for (const p of same) p.twin = twinClass;
      }
    }
    const areas = pieces.map((p) => p.area);
    const defect = Math.max(...areas) - Math.min(...areas);
    const valid = pieces.length >= 2 && pieces.every((p) => p.convex && !p.twin);
    const bounds = [];
    const used = new Set();
    const neighbours = pieces.map(() => new Set());
    for (const { k, m, e } of adj) {
      const a = regionOf[k];
      const b = regionOf[m];
      if (a !== b) {
        bounds.push(e);
        used.add(e);
        neighbours[a].add(b);
        neighbours[b].add(a);
      }
    }
    const idle = [...cuts].filter((e) => !used.has(e)); // cuts that separate nothing
    return {
      n, cells, regionOf, pieces, defect, valid, bounds, idle, neighbours,
      optimum: n < OPTIMUM.length ? OPTIMUM[n] : null,
    };
  }

  // neighbouring pieces get different colours (greedy, in the stable order of the pieces)
  // each piece takes, among the colours its neighbours leave free, the one used least so far: the whole
  // palette is spread over the partition, and neighbouring pieces never share a colour
  function colorPieces(an, k) {
    const color = new Array(an.pieces.length).fill(-1);
    const used = new Array(k).fill(0);
    for (const p of an.pieces) {
      const taken = new Set([...an.neighbours[p.id]].map((x) => color[x]));
      let c = -1;
      for (let q = 0; q < k; q += 1) if (!taken.has(q) && (c < 0 || used[q] < used[c])) c = q;
      if (c < 0) c = used.indexOf(Math.min(...used));
      color[p.id] = c;
      used[c] += 1;
    }
    return color;
  }

  const api = {
    OPTIMUM, N_MAX, DIRS, H, hexCells, inside, isConvex, thickness, strokeEdges, cutSet, analyse,
    colorPieces, world, edgeKey, parseEdge,
  };
  if (typeof module !== "undefined" && module.exports) {
    module.exports = api;
    return;
  }
  root.TarpCut = api;
  if (typeof document !== "undefined") {
    if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", () => ui(api));
    else ui(api);
  }

  // ------------------------------------------------------------------------------------------------
  // The page

  function ui(T) {
    const NS = "http://www.w3.org/2000/svg";
    const S = (tag, attrs) => {
      const el = document.createElementNS(NS, tag);
      if (attrs) for (const key of Object.keys(attrs)) el.setAttribute(key, attrs[key]);
      return el;
    };
    const f = (x) => Math.round(x * 1000) / 1000;
    const sv = (p) => `${f(p.x)} ${f(-p.y)}`; // world (y up) to the drawing (y down)

    const BASE = ["#35618E", "#D2A237", "#B23A2E", "#4F7A5B", "#6E8CA0"];
    // the pale tints of the paper's figures: each colour mixed with white (as taBlue!20 in TikZ)
    const tint = (hex, t) => {
      const c = [1, 3, 5].map((k) => parseInt(hex.slice(k, k + 2), 16));
      const m = c.map((v) => Math.round(255 + (v - 255) * t));
      return `rgb(${m[0]}, ${m[1]}, ${m[2]})`;
    };
    const TINTS = BASE.map((h) => tint(h, 0.22));

    const I18N = {
      en: {
        defect: "defect", side: "side", undo: "Undo", clear: "Clear", about: "About", trophies: "Trophies",
        plain: "Hide the numbers",
        countNote: "This lab counts its visits to see how it is used. It notes when you come, random numbers kept in your browser, your country (from your time zone), device type, language, the site you came from, what you do here (cuts, hexagon sizes, best results, buttons, links) and how long you stay. No name: your IP address reaches Google's servers, but the lab does not record it.", countAsked: "Your browser asks sites not to track it, so this lab does not count it.", privacy: "Privacy",
        countOff: "This browser is not counted.",
        countInfo: "How this lab counts its visits",
        tipShelf: "Your trophies, side by side", tipDefect: "The defect: the largest area minus the smallest", tipAbout: "About the problem, and how to play", tipMinus: "Make the hexagon smaller", tipPlus: "Make the hexagon larger", tipSide: "The side of the hexagon", tipUndo: "Undo the last cut", tipClear: "Remove every cut", tipPlain: "Hide or show the numbers", tipArxiv: "Read the paper on arXiv", tipGithub: "The code and the data on GitHub",
        close: "Close", area: "area", notConvex: "not convex", twin: "same shape as another piece",
        sides: "Your sides", unknown: "nobody knows", minus: "Smaller hexagon", plus: "Larger hexagon",
        cupSmall: "Different convex pieces", cupBig: "The smallest possible defect",
        cupUnknown: "For this side nobody knows the smallest defect",
        title: "Cut the hexagon",
        body: [
          "Cut the regular hexagon of side <i>n</i> along the lines of the grid into convex pieces, no two of the same shape: a turned or flipped copy counts as the same shape. The <b>defect</b> is the largest area minus the smallest. How small can you make it?",
          "Drag along a line to cut. Tap a cut to remove it.",
          "For sides 1 to 12 the smallest possible defect is known, from two independent exhaustive computer searches. From side 13 on, nobody knows.",
          "The same question, on paper and with coloured pencils, became an art-and-maths workshop for girls at Élargis tes Horizons (Geneva, November 2026): <i>low floor, no ceiling</i>, from mathematical research to outreach.",
        ],
        cite: "How to cite:", citeName: "Érika Roldán", code: "Code and data", onArxiv: "The paper on arXiv", onGithub: "Code and data on GitHub", made: "Designed with math love", byWord: "by", dr: "Dr. Erika Roldán Roa",
        install: "Install the lab", later: "Not now",
        installIos: "To install it, tap Share, then Add to Home Screen.",
        installMac: "To install it, choose File, then Add to Dock, in Safari.",
        installFirefox: "Firefox does not install web apps; Chrome, Edge or Safari can.",
      },
      fr: {
        defect: "écart", side: "côté", undo: "Annuler", clear: "Tout effacer", about: "À propos", trophies: "Trophées",
        plain: "Cacher les nombres",
        countNote: "Ce labo compte ses visites pour voir comment il sert. Il note quand tu viens, des nombres au hasard gardés dans ton navigateur, ton pays (d'après ton fuseau horaire), ton type d'appareil, ta langue, le site d'où tu viens, ce que tu fais ici (coupes, tailles d'hexagone, meilleurs résultats, boutons, liens) et combien de temps tu restes. Pas de nom\u00a0: ton adresse IP passe par les serveurs de Google, mais le labo ne la note pas.", countAsked: "Ton navigateur demande aux sites de ne pas le suivre\u00a0: ce labo ne le compte pas.", privacy: "Vie privée",
        countOff: "Ce navigateur n'est pas compté.",
        countInfo: "Comment ce labo compte ses visites",
        tipShelf: "Tes trophées, côté par côté", tipDefect: "L'écart\u00a0: la plus grande aire moins la plus petite", tipAbout: "À propos du problème, et comment jouer", tipMinus: "Réduire l'hexagone", tipPlus: "Agrandir l'hexagone", tipSide: "Le côté de l'hexagone", tipUndo: "Annuler la dernière coupe", tipClear: "Effacer toutes les coupes", tipPlain: "Cacher ou montrer les nombres", tipArxiv: "Lire l'article sur arXiv", tipGithub: "Le code et les données sur GitHub",
        close: "Fermer", area: "aire", notConvex: "pas convexe", twin: "même forme qu'une autre pièce",
        sides: "Tes côtés", unknown: "personne ne sait", minus: "Hexagone plus petit", plus: "Hexagone plus grand",
        cupSmall: "Des pièces convexes toutes différentes", cupBig: "Le plus petit écart possible",
        cupUnknown: "Pour ce côté, personne ne connaît le plus petit écart",
        title: "Découpe l'hexagone",
        body: [
          "Découpe l'hexagone régulier de côté <i>n</i> le long des lignes de la grille en pièces convexes, toutes de formes différentes : une copie tournée ou retournée compte comme la même forme. L'<b>écart</b>, c'est la plus grande aire moins la plus petite. Jusqu'où peux-tu le faire descendre ?",
          "Glisse le long d'une ligne pour couper. Touche une coupe pour l'effacer.",
          "Pour les côtés 1 à 12, le plus petit écart possible est connu, grâce à deux recherches exhaustives indépendantes par ordinateur. À partir du côté 13, personne ne le connaît.",
          "La même question, sur papier et aux crayons de couleur, est devenue un atelier art et maths pour les filles à Élargis tes Horizons (Genève, novembre 2026) : <i>low floor, no ceiling</i>, de la recherche en mathématiques à la médiation scientifique.",
        ],
        cite: "Pour citer\u00a0:", citeName: "Érika Roldán", code: "Code et données", onArxiv: "L'article sur arXiv", onGithub: "Code et données sur GitHub", made: "Conçu avec l'amour des maths", byWord: "par", dr: "Dr. Erika Roldán Roa",
        install: "Installer le labo", later: "Plus tard",
        installIos: "Pour l'installer, touche Partager, puis Sur l'écran d'accueil.",
        installMac: "Pour l'installer, choisis Fichier, puis Ajouter au Dock, dans Safari.",
        installFirefox: "Firefox n'installe pas les applications web ; Chrome, Edge ou Safari le peuvent.",
      },
      es: {
        defect: "defecto", side: "lado", undo: "Deshacer", clear: "Borrar todo", about: "Acerca de", trophies: "Trofeos",
        plain: "Ocultar los números",
        countNote: "Este laboratorio cuenta sus visitas para ver cómo se usa. Anota cuándo vienes, números al azar guardados en tu navegador, tu país (según tu zona horaria), tu tipo de aparato, tu idioma, el sitio de donde vienes, lo que haces aquí (cortes, tamaños de hexágono, mejores resultados, botones, enlaces) y cuánto tiempo te quedas. Sin nombre: tu dirección IP pasa por los servidores de Google, pero el laboratorio no la anota.", countAsked: "Tu navegador pide a los sitios que no lo sigan, así que este laboratorio no lo cuenta.", privacy: "Privacidad",
        countOff: "Este navegador no se cuenta.",
        countInfo: "Cómo cuenta este laboratorio sus visitas",
        tipShelf: "Tus trofeos, lado por lado", tipDefect: "El defecto: el área más grande menos la más pequeña", tipAbout: "Acerca del problema, y cómo jugar", tipMinus: "Hacer el hexágono más pequeño", tipPlus: "Hacer el hexágono más grande", tipSide: "El lado del hexágono", tipUndo: "Deshacer el último corte", tipClear: "Borrar todos los cortes", tipPlain: "Ocultar o mostrar los números", tipArxiv: "Leer el artículo en arXiv", tipGithub: "El código y los datos en GitHub",
        close: "Cerrar", area: "área", notConvex: "no es convexa", twin: "misma forma que otra pieza",
        sides: "Tus lados", unknown: "nadie lo sabe", minus: "Hexágono más pequeño", plus: "Hexágono más grande",
        cupSmall: "Piezas convexas todas distintas", cupBig: "El menor defecto posible",
        cupUnknown: "Para este lado nadie conoce el menor defecto",
        title: "Corta el hexágono",
        body: [
          "Corta el hexágono regular de lado <i>n</i> a lo largo de las líneas de la cuadrícula en piezas convexas, todas de formas distintas: una copia girada o volteada cuenta como la misma forma. El <b>defecto</b> es el área más grande menos la más pequeña. ¿Qué tan pequeño puedes hacerlo?",
          "Arrastra a lo largo de una línea para cortar. Toca un corte para borrarlo.",
          "Para los lados 1 a 12 se conoce el menor defecto posible, gracias a dos búsquedas exhaustivas independientes por computadora. A partir del lado 13, nadie lo sabe.",
          "La misma pregunta, en papel y con lápices de colores, se convirtió en un taller de arte y matemáticas para chicas en Élargis tes Horizons (Ginebra, noviembre de 2026): <i>low floor, no ceiling</i>, de la investigación matemática a la divulgación.",
        ],
        cite: "Cómo citar:", citeName: "Érika Roldán", code: "Código y datos", onArxiv: "El artículo en arXiv", onGithub: "Código y datos en GitHub", made: "Diseñado con amor matemático", byWord: "por la", dr: "Dra. Erika Roldán Roa",
        install: "Instalar el laboratorio", later: "Ahora no",
        installIos: "Para instalarlo, toca Compartir y elige agregarlo a la pantalla de inicio.",
        installMac: "Para instalarlo, elige Archivo y luego Añadir al Dock, en Safari.",
        installFirefox: "Firefox no instala aplicaciones web; Chrome, Edge o Safari sí.",
      },
      de: {
        defect: "Defekt", side: "Seite", undo: "Rückgängig", clear: "Alles löschen", about: "Über", trophies: "Pokale",
        plain: "Zahlen ausblenden",
        countNote: "Dieses Labor zählt seine Besuche, um zu sehen, wie es genutzt wird. Es notiert, wann du kommst, Zufallszahlen in deinem Browser, dein Land (aus deiner Zeitzone), deine Geräteart, deine Sprache, die Website, von der du kommst, was du hier machst (Schnitte, Sechseckgrößen, beste Ergebnisse, Knöpfe, Links) und wie lange du bleibst. Kein Name: Deine IP-Adresse geht über die Server von Google, aber das Labor notiert sie nicht.", countAsked: "Dein Browser bittet Websites, ihm nicht zu folgen, also zählt dieses Labor ihn nicht.", privacy: "Datenschutz",
        countOff: "Dieser Browser wird nicht gezählt.",
        countInfo: "Wie dieses Labor seine Besuche zählt",
        tipShelf: "Deine Pokale, Seite für Seite", tipDefect: "Der Defekt: die größte Fläche minus die kleinste", tipAbout: "Über das Problem und wie man spielt", tipMinus: "Das Sechseck verkleinern", tipPlus: "Das Sechseck vergrößern", tipSide: "Die Seitenlänge des Sechsecks", tipUndo: "Den letzten Schnitt rückgängig machen", tipClear: "Alle Schnitte löschen", tipPlain: "Die Zahlen aus- oder einblenden", tipArxiv: "Den Artikel auf arXiv lesen", tipGithub: "Code und Daten auf GitHub",
        close: "Schließen", area: "Fläche", notConvex: "nicht konvex", twin: "gleiche Form wie ein anderes Teil",
        sides: "Deine Seiten", unknown: "niemand weiß es", minus: "Kleineres Sechseck", plus: "Größeres Sechseck",
        cupSmall: "Lauter verschiedene konvexe Teile", cupBig: "Der kleinstmögliche Defekt",
        cupUnknown: "Für diese Seite kennt niemand den kleinsten Defekt",
        title: "Zerschneide das Sechseck",
        body: [
          "Zerschneide das regelmäßige Sechseck der Seitenlänge <i>n</i> entlang der Gitterlinien in konvexe Teile, keine zwei von derselben Form: eine gedrehte oder gespiegelte Kopie zählt als dieselbe Form. Der <b>Defekt</b> ist die größte Fläche minus die kleinste. Wie klein kannst du ihn machen?",
          "Ziehe entlang einer Linie, um zu schneiden. Tippe auf einen Schnitt, um ihn zu entfernen.",
          "Für die Seitenlängen 1 bis 12 ist der kleinstmögliche Defekt bekannt, aus zwei unabhängigen erschöpfenden Computersuchen. Ab Seitenlänge 13 weiß es niemand.",
          "Dieselbe Frage wurde, auf Papier und mit Buntstiften, zu einem Kunst-und-Mathematik-Workshop für Mädchen bei Élargis tes Horizons (Genf, November 2026): <i>low floor, no ceiling</i>, von der mathematischen Forschung zur Wissenschaftsvermittlung.",
        ],
        cite: "Zitieren:", citeName: "Érika Roldán", code: "Code und Daten", onArxiv: "Der Artikel auf arXiv", onGithub: "Code und Daten auf GitHub", made: "Mit Liebe zur Mathematik gestaltet", byWord: "von", dr: "Dr. Erika Roldán Roa",
        install: "Labor installieren", later: "Nicht jetzt",
        installIos: "Zum Installieren: Teilen antippen, dann Zum Home-Bildschirm.",
        installMac: "Zum Installieren in Safari Ablage wählen, dann Zum Dock hinzufügen.",
        installFirefox: "Firefox installiert keine Web-Apps; Chrome, Edge oder Safari können es.",
      },
    };
    const PAPER_TITLE = "The Sophie Taeuber-Arp Problem: Partitioning Hexagons into Non-Congruent Convex Polyiamonds";
    const PAPER_URL = "https://github.com/ErikaRoldanRoa/sophie-taeuber-arp-problem";
    const ARXIV_URL = "https://arxiv.org/abs/2612.12915";
    const STORE = "tarp-cut:v1:";
    const load = (k, d) => {
      try {
        const v = localStorage.getItem(STORE + k);
        return v === null ? d : JSON.parse(v);
      } catch (e) {
        return d;
      }
    };
    const save = (k, v) => {
      try {
        localStorage.setItem(STORE + k, JSON.stringify(v));
      } catch (e) { /* private mode: the lab still works, it only forgets */ }
    };

    const $ = (id) => document.getElementById(id);
    const board = $("board");
    const layers = {};
    for (const name of ["pieces", "grid", "idle", "bounds", "labels", "preview"]) {
      layers[name] = S("g", { class: `layer-${name}` });
    }
    const defs = S("defs");
    defs.innerHTML =
      '<pattern id="hatch" patternUnits="userSpaceOnUse" width="0.34" height="0.34" patternTransform="rotate(45)">'
      + '<rect id="hatch-bg" width="0.34" height="0.34" fill="#e8e2d4"/><line id="hatch-line" x1="0" y1="0" x2="0" y2="0.34" stroke="#8b8273" stroke-width="0.09"/></pattern>'
      + '<pattern id="twin" patternUnits="userSpaceOnUse" width="0.3" height="0.3" patternTransform="rotate(-45)">'
      + '<line id="twin-line" x1="0" y1="0" x2="0" y2="0.3" stroke="#B23A2E" stroke-width="0.07" stroke-opacity="0.55"/></pattern>';
    board.appendChild(defs);
    for (const name of Object.keys(layers)) board.appendChild(layers[name]);

    const state = {
      n: Math.min(Math.max(load("n", 1), 1), T.N_MAX),
      lang: load("lang", null) || ((navigator.language || "en").slice(0, 2) in I18N ? (navigator.language || "en").slice(0, 2) : "en"),
      strokes: {}, undo: {}, best: load("best", {}),
      plain: load("plain", false) === true,
      an: null,
    };
    if (!(state.lang in I18N)) state.lang = "en";
    const strokes = () => {
      if (!state.strokes[state.n]) state.strokes[state.n] = load(`strokes:${state.n}`, []);
      return state.strokes[state.n];
    };
    const undoStack = () => {
      if (!state.undo[state.n]) state.undo[state.n] = [];
      return state.undo[state.n];
    };
    const t = (k) => I18N[state.lang][k];

    // ---- visits, counted without knowing who visits: a random number kept in this browser (renewed after 13 months),
    // the time zone, the kind of device, the site the visitor came from, how long the page was seen and what was done in
    // it. Only on the published site; never by an automated browser, never when the browser asks sites not to track it,
    // never once a link carrying ?nous switched this browser off (the lab shows no button for it). A visit
    // is one tab, reloads included, and ends after 30 minutes away; its clock stops two minutes after the last touch,
    // key or move. What it sends holds no name and no address, and goes without cookies (a fetch kept alive, never a beacon).
    const count = (() => {
      const ENDPOINT = "https://script.google.com/macros/s/AKfycbxR84v8EDB4bV5icuTFLuRPZn5g0fwYmQd9fm0vPKkOGERLzldZwkV0JTup3UxFX5g/exec";
      const REF = "tarp-lab", OFF = "count:off", HOST = "erikaroldanroa.github.io", VISIT = STORE + "visit", ANON = STORE + "anon";
      const AWAY = 30 * 60 * 1000, IDLE = 2 * 60 * 1000;
      const params = new URLSearchParams(location.search);
      const read = (k) => { try { return localStorage.getItem(k); } catch (e) { return null; } };
      const write = (k, v) => {
        try { if (v === null) localStorage.removeItem(k); else localStorage.setItem(k, v); } catch (e) { /* private mode */ }
        try { if (v === null) sessionStorage.removeItem(k); else sessionStorage.setItem(k, v); } catch (e) { /* refused */ }
      };
      let mem = false;   // the switch held here too, so a browser that refuses storage is not counted once it said so
      const stop = () => { mem = true; write(OFF, "1"); write(ANON, null); };   // this browser's number goes with it
      const tag = (params.get("from") || "").toLowerCase();
      if (params.has("nous") || params.has("from")) {   // read once, then gone from the address: a shared link carries neither
        if (params.has("nous")) stop();
        params.delete("nous");
        params.delete("from");
        const q = params.toString();
        try { history.replaceState(history.state, "", location.pathname + (q ? "?" + q : "") + location.hash); } catch (e) { /* kept */ }
      }
      const off = () => {
        if (mem || read(OFF) === "1") return true;
        try { return sessionStorage.getItem(OFF) === "1"; } catch (e) { return false; }
      };
      const asked = () => {
        try { return navigator.globalPrivacyControl === true || navigator.doNotTrack === "1" || window.doNotTrack === "1"; } catch (e) { return false; }
      };
      const allowed = () => {
        try {
          return location.hostname === HOST && navigator.webdriver !== true && !off() && !asked()
            && !params.has("live")
            && !/\bbot\b|bot[/;]|crawl|spider|slurp|preview|lighthouse|headless/i.test(navigator.userAgent || "")
            && typeof fetch === "function";
        } catch (e) {
          return false;
        }
      };
      const rid = () => {
        const b = new Uint8Array(8);
        try { crypto.getRandomValues(b); } catch (e) { for (let i = 0; i < 8; i++) b[i] = Math.floor(Math.random() * 256); }
        return "v-" + Array.from(b, (x) => x.toString(16).padStart(2, "0")).join("");
      };
      // where the visitor came from: the tag a link carried, else the site of the page before: its domain, never a
      // subdomain (which can name a person or a department) and never its path
      const site = (h) => {
        h = h.replace(/\.$/, "");
        if (h === HOST) return h;
        if (!/^[a-z0-9.-]+$/.test(h) || /^[0-9.]+$/.test(h) || h.indexOf(".") < 0) return "";   // no address, no lone name
        if (/\.(local|localdomain|lan|home|internal|intranet|corp|private|localhost|test|example|invalid|arpa)$/.test(h)) return "";   // a machine's or a home network's own name
        const p = h.split(".");
        const k = p.length > 2 && p[p.length - 1].length === 2 && /^(ac|co|com|edu|gov|net|org)$/.test(p[p.length - 2]) ? 3 : 2;
        const d = p.slice(-k).join(".");
        return d === "lnkd.in" ? "linkedin.com" : d;   // LinkedIn's short links
      };
      // an app's own browser often gives no page before: LinkedIn's, Instagram's and Facebook's name their app
      const app = () => {
        const ua = navigator.userAgent || "";
        return /LinkedInApp/i.test(ua) ? "linkedin.com" : /Instagram/i.test(ua) ? "instagram.com"
          : /FBAN|FBAV|FB_IAB|FBIOS/.test(ua) ? "facebook.com" : "";
      };
      const source = () => {
        if (/^[a-z][a-z0-9-]{1,23}$/.test(tag)) return tag;   // a link's tag names where the link was put, never a person
        let s = "";
        try { const u = new URL(document.referrer); s = /^https?:$/.test(u.protocol) ? site(u.hostname.toLowerCase()) : ""; } catch (e) { s = ""; }
        return s || app();
      };
      const fresh = (first) => ({ id: rid(), from: first ? source() : "", secs: 0, last: Date.now(), landed: false, stays: 0,
        sentActs: "", sentSecs: -1, acts: {}, touched: [] });
      let visit = null;
      try { visit = JSON.parse(sessionStorage.getItem(VISIT) || "null"); } catch (e) { visit = null; }
      if (!visit || typeof visit !== "object" || !/^v-[0-9a-f]{16}$/.test(String(visit.id)) || typeof visit.acts !== "object"
          || !visit.acts || !Array.isArray(visit.touched)) {
        visit = fresh(true);
      }
      const keep = () => { try { sessionStorage.setItem(VISIT, JSON.stringify(visit)); } catch (e) { /* not kept */ } };
      const renew = (first) => {   // back after 30 minutes away: a new visit, from the link that opened it, else from no site
        if (visit.landed && !(Date.now() - visit.last <= AWAY)) { visit = fresh(first); keep(); }
      };
      const nav = (() => { try { return performance.getEntriesByType("navigation")[0].type; } catch (e) { return ""; } })();
      renew(nav === "navigate");   // a tab opened again from a link keeps where it came from; a reload or a restore does not
      const anon = () => {
        const d = new Date(), month = d.getFullYear() * 12 + d.getMonth();
        let a = load("anon", null);
        if (!a || typeof a.id !== "string" || !(month - a.born >= 0 && month - a.born <= 12)) {
          a = { id: (crypto.randomUUID ? crypto.randomUUID() : rid().slice(2) + rid().slice(2)), born: month };
          save("anon", a);
        }
        return a.id;
      };
      const zone = () => { try { return Intl.DateTimeFormat().resolvedOptions().timeZone || ""; } catch (e) { return ""; } };
      const device = () => {
        const mq = (q) => !!(window.matchMedia && window.matchMedia(q).matches);
        const side = Math.min(screen.width || 0, screen.height || 0);
        const kind = !mq("(pointer: coarse)") ? "desktop" : side && side < 600 ? "phone" : "tablet";
        return kind + (mq("(display-mode: standalone)") || navigator.standalone === true ? "-app" : "");
      };
      // true once the browser has queued it; counting never stops the lab. A fetch kept alive goes without cookies and
      // follows the server's redirect to its answer (a browser refuses a no-cors fetch that would not); a browser that
      // cannot keep a fetch alive still sends it while the page lives. Never a beacon: a beacon carries cookies.
      const send = (body) => {
        try {
          fetch(ENDPOINT, { method: "POST", body: JSON.stringify(body), keepalive: true, credentials: "omit", mode: "no-cors" })
            .catch(() => { /* lost: never retried, so a visit is never written twice */ });
          return true;
        } catch (e) {
          return false;
        }
      };
      let since = document.visibilityState === "visible" && !document.prerendering ? performance.now() : null;
      let lastInput = performance.now();
      const upto = (now) => Math.max(since, Math.min(now, lastInput + IDLE));   // the clock stops two minutes after the last input
      const seen = () => visit.secs + (since === null ? 0 : (upto(performance.now()) - since) / 1000);
      const wake = () => {
        const now = performance.now();
        if (since !== null && now - lastInput > IDLE) { visit.secs += (upto(now) - since) / 1000; since = now; }
        lastInput = now;
      };
      ["pointerdown", "pointermove", "keydown", "wheel", "touchstart", "scroll"]
        .forEach((ev) => window.addEventListener(ev, wake, { capture: true, passive: true }));
      let timer = 0;
      const arm = () => {
        clearTimeout(timer);
        if (!visit.landed && since !== null && allowed()) timer = setTimeout(land, Math.max(0, 2000 - seen() * 1000));
      };
      function land() {
        if (visit.landed || !allowed()) return;
        if (seen() < 2) { arm(); return; }
        visit.landed = send({ action: "logLanding", ref: REF, anonId: anon(), lang: state.lang, geo: zone(),
          from: visit.from, device: device() });
        keep();
      }
      // the visit's totals, each time the page is hidden: for a new act or 2 more seconds, and past ten rows for a new act
      // or 30 more seconds, so that twenty rows reach the end of a long visit
      const stay = () => {
        if (!visit.landed || visit.stays >= 20 || !allowed()) return;
        const secs = Math.round(seen()), acts = JSON.stringify(visit.acts);
        if (acts === visit.sentActs && secs - visit.sentSecs < (visit.stays >= 10 ? 30 : 2)) return;
        if (send({ action: "logStay", ref: REF, visit: visit.id, secs, acts: visit.acts })) {
          visit.sentActs = acts;
          visit.sentSecs = secs;
          visit.stays++;
        }
        keep();
      };
      const pause = () => {
        if (since !== null) { visit.secs += (upto(performance.now()) - since) / 1000; since = null; }
        visit.last = Date.now();
        clearTimeout(timer);
        if (!visit.landed) land();   // seen two seconds, its timer not run yet
        keep();
        stay();
      };
      const resume = () => {
        if (since !== null || document.visibilityState !== "visible") return;
        renew(false);
        since = lastInput = performance.now();
        arm();
      };
      document.addEventListener("visibilitychange", () => { if (document.visibilityState === "hidden") pause(); else resume(); });
      window.addEventListener("pagehide", pause);
      window.addEventListener("pageshow", resume);
      document.addEventListener("prerenderingchange", resume);
      // what a visit does, noted only while this browser may be counted
      const tally = (k) => { if (off()) return; visit.acts[k] = Math.min(9999, (visit.acts[k] || 0) + 1); keep(); };
      const once = (k) => { if (off()) return; visit.acts[k] = 1; keep(); };
      const note = (k, v) => {
        if (off()) return;
        const l = Array.isArray(visit.acts[k]) ? visit.acts[k] : (visit.acts[k] = []);
        if (!l.includes(v) && l.length < 30) l.push(v);
      };
      const touch = () => { if (!visit.touched.includes(state.n)) visit.touched.push(state.n); };
      const link = (ev) => {
        const a = ev.target && ev.target.closest ? ev.target.closest("a[href]") : null;
        if (!a) return;
        if (/^https:\/\/arxiv\.org\//.test(a.href)) tally("arxiv");
        else if (/^https:\/\/github\.com\//.test(a.href)) tally("github");
      };
      document.addEventListener("click", link, true);
      document.addEventListener("auxclick", link, true);
      $("about-btn").addEventListener("click", () => once("about"));
      window.addEventListener("appinstalled", () => once("install"));
      function paint() {
        const no = off(), browser = asked();
        $("count-text").textContent = t("countNote") + (browser ? " " + t("countAsked") : no ? " " + t("countOff") : "");
      }
      // the note waits behind its (i), so the board stays quiet; each opening of the
      // explanation starts with it closed, and the word in the footer opens the explanation with the note open
      const countOpen = (open) => { $("count-more").hidden = !open; $("count-info").setAttribute("aria-expanded", String(open)); };
      $("count-info").addEventListener("click", () => countOpen($("count-more").hidden));
      $("about").addEventListener("close", () => countOpen(false));
      $("privacy").addEventListener("click", () => {
        once("privacy");
        $("about-btn").click();
        countOpen(true);
        requestAnimationFrame(() => { try { document.querySelector("#about .count-note").scrollIntoView({ block: "nearest" }); } catch (e) { /* shown */ } });
      });
      arm();
      return {
        paint,
        act(a) { touch(); tally(a.add ? "cuts" : a.remove ? "removed" : "cleared"); },
        undo() { touch(); tally("undo"); },
        plain() { tally("plain"); },
        lang(l) { note("lang", l); keep(); },
        side(n, an, optimal) {
          if (off()) return;
          note("sides", n);
          if (visit.touched.includes(n)) {   // a drawing kept from an earlier visit is not this visit's
            if (an.valid && an.pieces.length >= 2) {
              const b = visit.acts.best && typeof visit.acts.best === "object" ? visit.acts.best : (visit.acts.best = {});
              if (b[n] === undefined || an.defect < b[n]) b[n] = an.defect;
            }
            if (optimal) note("gold", n);
          }
          keep();
        },
      };
    })();

    // hatching of the same size on every screen and every side: about 8 px apart
    function sizePatterns(px) {
      const set = (id, attrs) => {
        const el = document.getElementById(id);
        if (el) for (const k of Object.keys(attrs)) el.setAttribute(k, f(attrs[k]));
      };
      for (const id of ["hatch", "twin"]) {
        const pat = document.getElementById(id);
        pat.setAttribute("width", f(8 * px));
        pat.setAttribute("height", f(8 * px));
      }
      set("hatch-bg", { width: 8 * px, height: 8 * px });
      set("hatch-line", { y2: 8 * px, "stroke-width": 1.6 * px });
      set("twin-line", { y2: 8 * px, "stroke-width": 1.6 * px });
    }

    function drawGrid(n) {
      const g = layers.grid;
      g.textContent = "";
      let d = "";
      const seg = (p, q) => {
        d += `M${sv(T.world(p))}L${sv(T.world(q))}`;
      };
      for (let k = -n + 1; k < n; k += 1) {
        seg({ i: Math.max(-n, -n - k), j: k }, { i: Math.min(n, n - k), j: k }); // j = k
        seg({ i: k, j: Math.max(-n, -n - k) }, { i: k, j: Math.min(n, n - k) }); // i = k
        const i0 = Math.max(-n, k - n);
        const i1 = Math.min(n, k + n);
        seg({ i: i0, j: k - i0 }, { i: i1, j: k - i1 }); // i + j = k
      }
      g.appendChild(S("path", { d, class: "grid" }));
    }

    function hexOutline(n) {
      const corners = [[n, 0], [0, n], [-n, n], [-n, 0], [0, -n], [n, -n]];
      return `M${corners.map(([i, j]) => sv(T.world({ i, j }))).join("L")}Z`;
    }

    function edgesPath(list) {
      let d = "";
      for (const e of list) {
        const [u, v] = T.parseEdge(e);
        d += `M${sv(T.world(u))}L${sv(T.world(v))}`;
      }
      return d;
    }

    function labelSpot(p) {
      let x = 0;
      let y = 0;
      const cents = p.cells.map((c) => LT.cellCentroidWorld(c));
      for (const c of cents) {
        x += c.x;
        y += c.y;
      }
      x /= cents.length;
      y /= cents.length;
      if (p.convex) return { x, y };
      let best = cents[0];
      let bd = Infinity;
      for (const c of cents) {
        const dd = (c.x - x) ** 2 + (c.y - y) ** 2;
        if (dd < bd) {
          bd = dd;
          best = c;
        }
      }
      return best;
    }

    function render() {
      const n = state.n;
      const an = T.analyse(n, strokes());
      state.an = an;
      const m = 0.18 + 0.06 * n;
      const px = (2 * n + 2 * m) / (board.getBoundingClientRect().width || 600);
      state.px = px;
      sizePatterns(px);
      board.setAttribute("viewBox", `${f(-n - m)} ${f(-n * T.H - m)} ${f(2 * n + 2 * m)} ${f(2 * n * T.H + 2 * m)}`);
      board.style.setProperty("--n", n);
      if (state.gridN !== n) {
        drawGrid(n);
        state.gridN = n;
      }
      for (const name of ["pieces", "idle", "bounds", "labels"]) layers[name].textContent = "";
      const colors = T.colorPieces(an, TINTS.length);
      for (const p of an.pieces) {
        let d = "";
        for (const c of p.cells) {
          const vs = LT.cellWorldVertices(c);
          d += `M${sv(vs[0])}L${sv(vs[1])}L${sv(vs[2])}Z`;
        }
        const g = S("g", { class: "piece-group" });
        g.appendChild(S("path", { d, class: "piece", fill: TINTS[colors[p.id]] }));
        if (!p.convex) g.appendChild(S("path", { d, class: "hatch", fill: "url(#hatch)" }));
        if (p.twin) g.appendChild(S("path", { d, class: "twin", fill: "url(#twin)" }));
        const tip = S("title");
        tip.textContent = `${t("area")} ${p.area}${p.convex ? "" : ` · ${t("notConvex")}`}${p.twin ? ` · ${t("twin")}` : ""}`;
        g.appendChild(tip);
        layers.pieces.appendChild(g);
        if (an.pieces.length > 1 || n <= 3) {
          const spot = labelSpot(p);
          const fs = Math.min(Math.max(Math.min(0.3 * Math.sqrt(p.area), 0.55 * T.thickness(p.cells)), 12 * px), 54 * px);
          const text = S("text", {
            x: f(spot.x), y: f(-spot.y), class: `label${p.convex ? "" : " off"}`,
            "font-size": f(fs), "dominant-baseline": "central", "text-anchor": "middle",
          });
          text.textContent = String(p.area);
          if (p.twin) {
            const mark = S("tspan", { class: "twin-mark", dx: f(fs * 0.1), "font-size": f(fs * 0.72) });
            mark.textContent = "≅";
            text.appendChild(mark);
          }
          layers.labels.appendChild(text);
        }
      }
      if (an.idle.length) layers.idle.appendChild(S("path", { d: edgesPath(an.idle), class: "idle" }));
      layers.bounds.appendChild(S("path", { d: edgesPath(an.bounds), class: "bound" }));
      layers.bounds.appendChild(S("path", { d: hexOutline(n), class: "outline" }));
      score(an);
      save(`strokes:${n}`, strokes());
    }

    function score(an) {
      const n = an.n;
      const el = $("defect");
      const box = $("score");
      el.textContent = an.pieces.length < 2 ? "—" : String(an.defect);
      box.classList.toggle("invalid", an.pieces.length >= 2 && !an.valid);
      const optimal = an.valid && an.optimum !== null && an.defect === an.optimum;
      box.classList.toggle("optimal", optimal);
      if (an.valid) {
        const prev = state.best[n];
        if (prev === undefined || an.defect < prev) {
          state.best[n] = an.defect;
          save("best", state.best);
        }
      }
      count.side(n, an, optimal);
      const best = state.best[n];
      $("cup-small").classList.toggle("on", best !== undefined);
      const big = $("cup-big");
      big.classList.toggle("on", best !== undefined && an.optimum !== null && best === an.optimum);
      big.classList.toggle("unknown", an.optimum === null);
      big.dataset.tip = an.optimum === null ? "cupUnknown" : "cupBig";
      $("cup-small").dataset.tip = "cupSmall";
      $("n-val").textContent = String(n);
      $("n-minus").disabled = n <= 1;
      $("n-plus").disabled = n >= T.N_MAX;
      $("undo").disabled = !undoStack().length;
      $("clear").disabled = !strokes().length;
    }

    // ---- cutting
    let drag = null;
    function toWorld(ev) {
      const pt = board.createSVGPoint();
      pt.x = ev.clientX;
      pt.y = ev.clientY;
      const p = pt.matrixTransform(board.getScreenCTM().inverse());
      return { x: p.x, y: -p.y };
    }
    function nearestVertex(w) {
      const n = state.n;
      const j0 = w.y / T.H;
      const i0 = w.x - j0 / 2;
      let best = null;
      let bd = Infinity;
      for (let j = Math.floor(j0) - 1; j <= Math.ceil(j0) + 1; j += 1) {
        for (let i = Math.floor(i0) - 1; i <= Math.ceil(i0) + 1; i += 1) {
          const v = { i, j };
          if (!T.inside(n, v)) continue;
          const p = T.world(v);
          const dd = (p.x - w.x) ** 2 + (p.y - w.y) ** 2;
          if (dd < bd) {
            bd = dd;
            best = v;
          }
        }
      }
      return best ? { v: best, dist: Math.sqrt(bd) } : null;
    }
    function aim(start, w) {
      const p0 = T.world(start);
      const vx = w.x - p0.x;
      const vy = w.y - p0.y;
      let best = 0;
      let bdot = -Infinity;
      T.DIRS.forEach(([di, dj], k) => {
        const u = T.world({ i: di, j: dj });
        const dot = vx * u.x + vy * u.y;
        if (dot > bdot) {
          bdot = dot;
          best = k;
        }
      });
      let len = Math.max(0, Math.round(bdot));
      const [di, dj] = T.DIRS[best];
      while (len > 0 && !T.inside(state.n, { i: start.i + len * di, j: start.j + len * dj })) len -= 1;
      return { p: start, d: best, len };
    }
    function drawPreview(s) {
      const g = layers.preview;
      g.textContent = "";
      if (!s) return;
      const a = T.world(s.p);
      g.appendChild(S("circle", { cx: f(a.x), cy: f(-a.y), r: f(6 * (state.px || 0.02)), class: "pin" }));
      if (s.len > 0) {
        const [di, dj] = T.DIRS[s.d];
        const b = T.world({ i: s.p.i + s.len * di, j: s.p.j + s.len * dj });
        g.appendChild(S("line", { x1: f(a.x), y1: f(-a.y), x2: f(b.x), y2: f(-b.y), class: "aim" }));
      }
    }
    function distToStroke(w, s) {
      const [di, dj] = T.DIRS[s.d];
      const a = T.world(s.p);
      const b = T.world({ i: s.p.i + s.len * di, j: s.p.j + s.len * dj });
      const vx = b.x - a.x;
      const vy = b.y - a.y;
      const L = vx * vx + vy * vy;
      const tt = L ? Math.max(0, Math.min(1, ((w.x - a.x) * vx + (w.y - a.y) * vy) / L)) : 0;
      return Math.hypot(a.x + tt * vx - w.x, a.y + tt * vy - w.y);
    }
    function act(action) {
      const list = strokes();
      if (action.add) list.push(action.add);
      if (action.remove) list.splice(action.at, 1);
      if (action.clear) list.length = 0;
      undoStack().push(action);
      count.act(action);
      render();
    }

    board.addEventListener("pointerdown", (ev) => {
      if (ev.button !== undefined && ev.button !== 0) return;
      const w = toWorld(ev);
      const near = nearestVertex(w);
      if (!near) return;
      ev.preventDefault();
      board.setPointerCapture(ev.pointerId);
      drag = { id: ev.pointerId, start: near.v, w0: w, s: { p: near.v, d: 0, len: 0 }, moved: false };
      drawPreview(drag.s);
    });
    board.addEventListener("pointermove", (ev) => {
      if (!drag || ev.pointerId !== drag.id) return;
      const w = toWorld(ev);
      if (Math.hypot(w.x - drag.w0.x, w.y - drag.w0.y) > 0.3) drag.moved = true;
      drag.s = aim(drag.start, w);
      drawPreview(drag.s);
    });
    const finish = (ev) => {
      if (!drag || ev.pointerId !== drag.id) return;
      const d = drag;
      drag = null;
      drawPreview(null);
      if (ev.type === "pointercancel") return;
      if (d.moved && d.s.len > 0) {
        act({ add: { p: d.s.p, d: d.s.d, len: d.s.len } });
        return;
      }
      if (!d.moved) { // a tap: remove the nearest cut under the finger
        const w = toWorld(ev);
        const list = strokes();
        let at = -1;
        let bd = 0.32;
        list.forEach((s, k) => {
          const dd = distToStroke(w, s);
          if (dd <= bd) {
            bd = dd;
            at = k;
          }
        });
        if (at >= 0) act({ remove: list[at], at });
      }
    };
    board.addEventListener("pointerup", finish);
    board.addEventListener("pointercancel", finish);

    // ---- controls
    function setN(n) {
      state.n = Math.min(Math.max(n, 1), T.N_MAX);
      save("n", state.n);
      render();
    }
    $("n-minus").addEventListener("click", () => setN(state.n - 1));
    $("n-plus").addEventListener("click", () => setN(state.n + 1));
    $("undo").addEventListener("click", () => {
      const a = undoStack().pop();
      if (!a) return;
      count.undo();
      const list = strokes();
      if (a.add) list.splice(list.lastIndexOf(a.add), 1);
      if (a.remove) list.splice(a.at, 0, a.remove);
      if (a.clear) list.push(...a.clear);
      render();
    });
    $("clear").addEventListener("click", () => {
      if (strokes().length) act({ clear: strokes().slice() });
    });
    // the numbers on or off: the colours alone, to look at the composition
    function applyPlain() {
      board.classList.toggle("plain", state.plain);
      $("plain").setAttribute("aria-pressed", String(state.plain));
    }
    $("plain").addEventListener("click", () => {
      state.plain = !state.plain;
      save("plain", state.plain);
      count.plain();
      applyPlain();
    });
    applyPlain();

    function fillCase() {
      const grid = $("case-grid");
      grid.textContent = "";
      for (let n = 1; n <= T.N_MAX; n += 1) {
        const b = document.createElement("button");
        b.type = "button";
        b.className = "tile";
        const best = state.best[n];
        const opt = n < T.OPTIMUM.length ? T.OPTIMUM[n] : null;
        if (n === state.n) b.classList.add("here");
        if (best !== undefined && opt !== null && best === opt) b.classList.add("gold");
        if (opt === null) b.classList.add("open");
        b.innerHTML = `<span class="tile-n">${n}</span><span class="tile-v">${best === undefined ? "·" : best}</span>`
          + (opt === null ? '<span class="tile-q">?</span>' : "");
        const word = t("side").charAt(0).toUpperCase() + t("side").slice(1);
        b.dataset.tipText = `${word} ${n}` + (opt === null ? `${state.lang === "fr" ? "\u00a0: " : ": "}${t("unknown")}` : "");
        b.setAttribute("aria-label", b.dataset.tipText + (best === undefined ? "" : ` · ${best}`));
        b.addEventListener("click", () => {
          $("case").close();
          setN(n);
        });
        grid.appendChild(b);
      }
    }
    $("shelf").addEventListener("click", () => {
      fillCase();
      $("case").showModal();
    });
    $("about-btn").addEventListener("click", () => $("about").showModal());
    for (const dlg of document.querySelectorAll("dialog")) {
      dlg.addEventListener("click", (ev) => {
        if (ev.target === dlg) dlg.close();
      });
    }
    for (const b of document.querySelectorAll("[data-close]")) {
      b.addEventListener("click", () => b.closest("dialog").close());
    }

    // ---- a short sentence for each icon and chip: under the mouse after a short wait, or at once for the keyboard's
    // focus; none on a touch screen, none on the languages, which say what they are
    const hint = document.createElement("div");
    hint.className = "tip";
    hint.hidden = true;
    hint.setAttribute("aria-hidden", "true");
    document.body.appendChild(hint);
    let hintFor = null, hintWait = 0;
    const hintText = (el) => el.dataset.tipText || (el.dataset.tip && t(el.dataset.tip)) || "";
    function hideHint() {
      clearTimeout(hintWait);
      hintFor = null;
      hint.hidden = true;
    }
    function showHint(el) {
      const text = hintText(el);
      if (!text || !el.isConnected) { hideHint(); return; }
      const host = el.closest("dialog[open]") || document.body;   // a sheet sits above the page: its sentence goes in it
      if (hint.parentNode !== host) host.appendChild(hint);
      hint.textContent = text;
      hint.hidden = false;
      hint.style.left = "0px";
      hint.style.top = "0px";
      const r = el.getBoundingClientRect(), o = hint.getBoundingClientRect(), m = 8;
      const x = Math.min(Math.max(m, r.left + r.width / 2 - o.width / 2), innerWidth - m - o.width);
      const y = r.bottom + m + o.height <= innerHeight - m ? r.bottom + m : Math.max(m, r.top - m - o.height);
      hint.style.left = `${x - o.left}px`;   // from where 0,0 landed, in case a sheet moves what is fixed inside it
      hint.style.top = `${y - o.top}px`;
      hintFor = el;
    }
    function hintTarget(ev) {
      const el = ev.target.closest ? ev.target.closest("[data-tip], [data-tip-text]") : null;
      if (el) return el;
      for (const d of document.querySelectorAll("[data-tip]:disabled")) {   // a disabled chip lets the pointer through
        const r = d.getBoundingClientRect();
        if (ev.clientX >= r.left && ev.clientX <= r.right && ev.clientY >= r.top && ev.clientY <= r.bottom) return d;
      }
      return null;
    }
    document.addEventListener("pointermove", (ev) => {
      if (ev.pointerType !== "mouse") return;
      const el = hintTarget(ev);
      if (el === hintFor) return;
      hideHint();
      if (!el) return;
      hintFor = el;
      hintWait = setTimeout(() => showHint(el), 350);
    });
    document.addEventListener("focusin", (ev) => {
      const el = ev.target.closest ? ev.target.closest("[data-tip], [data-tip-text]") : null;
      let keyboard = false;
      try { keyboard = ev.target.matches(":focus-visible"); } catch (e) { keyboard = false; }
      if (el && keyboard) { clearTimeout(hintWait); showHint(el); }
    });
    document.addEventListener("focusout", (ev) => { if (hintFor && hintFor.contains(ev.target)) hideHint(); });
    for (const type of ["pointerdown", "wheel", "resize", "blur"]) window.addEventListener(type, hideHint, { capture: true, passive: true });
    document.addEventListener("keydown", (ev) => { if (ev.key === "Escape") hideHint(); });
    document.documentElement.addEventListener("pointerleave", hideHint);
    for (const dlg of document.querySelectorAll("dialog")) dlg.addEventListener("close", hideHint);

    function applyLang() {
      document.documentElement.lang = state.lang;
      for (const el of document.querySelectorAll("[data-i18n]")) el.textContent = t(el.dataset.i18n);
      for (const el of document.querySelectorAll("[data-i18n-aria]")) el.setAttribute("aria-label", t(el.dataset.i18nAria));
      for (const b of document.querySelectorAll("[data-lang]")) b.classList.toggle("on", b.dataset.lang === state.lang);
      document.title = `${t("title")} · The Sophie Taeuber-Arp Problem`;
      $("about-body").innerHTML = t("body").map((p) => `<p>${p}</p>`).join("")
        + `<p class="ref"><b>${t("cite")}</b> ${t("citeName")}, <a href="${ARXIV_URL}" target="_blank" rel="noopener"><i>${PAPER_TITLE}</i></a>, arXiv:2612.12915, 2026. `
        + `<a href="${PAPER_URL}" target="_blank" rel="noopener">${t("code")}</a></p>`
        + `<p class="ref">${t("made")} <span class="byline">${t("byWord")} <a href="https://erikaroldan.net" target="_blank" rel="noopener">${t("dr")}</a></span></p>`;
      aboutInstall();
      count.paint();
      render();
    }
    for (const b of document.querySelectorAll("[data-lang]")) {
      b.addEventListener("click", () => {
        state.lang = b.dataset.lang;
        save("lang", state.lang);
        count.lang(state.lang);
        applyLang();
      });
    }

    let resizing = 0;
    window.addEventListener("resize", () => {
      cancelAnimationFrame(resizing);
      resizing = requestAnimationFrame(render);
    });

    // The install offer: the browser's own prompt behind one button; on iPhone and iPad, where there is none, the two
    // taps. Shown on a first visit until it is used or set aside (kept in the browser), and always in the explanation,
    // with the manual step where a browser has no prompt. Never in the installed app.
    const ua = navigator.userAgent || "";
    const standalone = (window.matchMedia && window.matchMedia("(display-mode: standalone)").matches) || navigator.standalone === true;
    const ios = /iPad|iPhone|iPod/.test(ua) || (navigator.platform === "MacIntel" && navigator.maxTouchPoints > 1);
    const macSafari = !ios && /Macintosh/.test(ua) && /Version\/[\d.]+.*Safari\//.test(ua) && !/Chrome|Chromium|Edg\/|Firefox|FxiOS/.test(ua);
    const firefox = /Firefox\//.test(ua) && !/Android/.test(ua);
    let deferred = null;
    const offer = $("install"), offerBtn = $("install-btn"), offerIos = $("install-ios");
    function offerSeen() { return load("install", "") === "done"; }
    function closeOffer() {
      offer.hidden = true;
      document.body.classList.remove("offer");
      save("install", "done");
      render();
    }
    function showOffer() {
      if (standalone || offerSeen()) return;
      offerBtn.hidden = !deferred;
      offerIos.hidden = !!deferred || !ios;
      if (offerBtn.hidden && offerIos.hidden) return;
      offer.hidden = false;
      document.body.classList.add("offer");
      render();
    }
    function aboutInstall() {
      const box = $("about-install"), btn = $("about-install-btn"), txt = $("about-install-text");
      const key = deferred ? "" : ios ? "installIos" : macSafari ? "installMac" : firefox ? "installFirefox" : "";
      btn.hidden = !deferred;
      txt.hidden = !key;
      if (key) txt.textContent = t(key);
      box.hidden = standalone || (!deferred && !key);
    }
    function askInstall() {
      if (!deferred) return;
      const d = deferred;
      deferred = null;
      d.prompt();
      const after = () => { closeOffer(); aboutInstall(); };
      if (d.userChoice && d.userChoice.then) d.userChoice.then(after, after); else after();
    }
    window.addEventListener("beforeinstallprompt", (e) => {
      e.preventDefault();
      if (standalone) return;
      deferred = e;
      showOffer();
      aboutInstall();
    });
    window.addEventListener("appinstalled", () => { deferred = null; closeOffer(); aboutInstall(); });
    offerBtn.addEventListener("click", askInstall);
    $("about-install-btn").addEventListener("click", askInstall);
    $("install-x").addEventListener("click", closeOffer);
    $("about-btn").addEventListener("click", aboutInstall);
    showOffer();
    aboutInstall();

    // A new version takes over in the background (sw.js); the page reloads itself the next time it is hidden, so the
    // switch is never seen, and the cuts and cups stay where they are (localStorage).
    if ("serviceWorker" in navigator) {
      let had = !!navigator.serviceWorker.controller, stale = false;
      navigator.serviceWorker.addEventListener("controllerchange", () => { if (had) stale = true; had = true; });
      document.addEventListener("visibilitychange", () => { if (document.hidden && stale) location.reload(); });
    }

    // where a lattice point sits on the screen
    root.TarpCutLab = {
      state,
      vertexClient(i, j) {
        const p = T.world({ i, j });
        const pt = board.createSVGPoint();
        pt.x = p.x;
        pt.y = -p.y;
        const q = pt.matrixTransform(board.getScreenCTM());
        return { x: q.x, y: q.y };
      },
    };
    applyLang();
  }
})(typeof globalThis !== "undefined" ? globalThis : this);
