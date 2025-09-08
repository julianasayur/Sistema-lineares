const readline = require("readline");

const SolutionType = {
  UNIQUE: "ÚNICA",
  INFINITE: "INFINITA",
  NONE: "NENHUM",
};

function isNearlyZero(x, eps = 1e-10) {
  return Math.abs(x) <= eps;
}

function cloneMatrix(A) {
  return A.map(row => row.slice());
}

function augment(A, b) {
  return A.map((row, i) => [...row, b[i]]);
}

function gaussianElimination(Ainput, binput, epsilon = 1e-10, logSteps = true) {
  const steps = [];
  const log = (msg) => { if (logSteps) steps.push(msg); };

  const n = Ainput.length;
  const A = cloneMatrix(Ainput);
  const b = binput.slice();

  let det = 1.0;
  let swapCount = 0;

  for (let k = 0; k < n; k++) {
    // Pivoteamento parcial
    let linhaPivo = k;
    let maxVal = Math.abs(A[k][k]);
    for (let i = k + 1; i < n; i++) {
      const v = Math.abs(A[i][k]);
      if (v > maxVal) { maxVal = v; linhaPivo = i; }
    }

    if (isNearlyZero(maxVal, epsilon)) {
      log(`Coluna ${k} ~ 0 ⇒ base ~ 0; tentando avançar`);
      continue;
    }

    if (linhaPivo !== k) {
      [A[k], A[linhaPivo]] = [A[linhaPivo], A[k]];
      [b[k], b[linhaPivo]] = [b[linhaPivo], b[k]];
      swapCount++;
      log(`Trocou linha ${k} ↔ ${linhaPivo}`);
    }

    const base = A[k][k];
    det *= base;
    log(`Base em (${k},${k}) = ${base}`);

    for (let i = k + 1; i < n; i++) {
      if (isNearlyZero(A[i][k], epsilon)) continue;
      const factor = A[i][k] / base;
      for (let j = k; j < n; j++) {
        A[i][j] -= factor * A[k][j];
        if (isNearlyZero(A[i][j], epsilon)) A[i][j] = 0.0;
      }
      b[i] -= factor * b[k];
      if (isNearlyZero(b[i], epsilon)) b[i] = 0.0;
      log(`L${i} = L${i} - (${factor.toFixed(6)}) * L${k}`);
    }
  }

  det *= (swapCount % 2 === 0 ? 1 : -1);

  function rankOf(mat) {
    let r = 0;
    for (let i = 0; i < mat.length; i++) {
      let nonZero = false;
      for (let j = 0; j < mat[0].length; j++) {
        if (!isNearlyZero(mat[i][j], epsilon)) { nonZero = true; break; }
      }
      if (nonZero) r++;
    }
    return r;
  }

  const rankA = rankOf(A);
  const rankAug = rankOf(augment(A, b));

  if (rankA < rankAug) {
    log(`rank(A)=${rankA} < rank([A|b])=${rankAug} ⇒ SEM solução`);
    return { type: SolutionType.NONE, x: null, rankA, rankAug, det: null, steps };
  }
  if (rankA < n) {
    log(`rank(A)=${rankA} = rank([A|b])=${rankAug} < n ⇒ infinitas soluções`);
    return { type: SolutionType.INFINITE, x: null, rankA, rankAug, det: null, steps };
  }

  const x = new Array(n).fill(0);
  for (let i = n - 1; i >= 0; i--) {
    let sum = 0;
    for (let j = i + 1; j < n; j++) sum += A[i][j] * x[j];
    const base = A[i][i];
    if (isNearlyZero(base, epsilon)) {
      log("Base zero na substituição retroativa ⇒ infinitas soluções");
      return { type: SolutionType.INFINITE, x: null, rankA, rankAug, det: null, steps };
    }
    x[i] = (b[i] - sum) / base;
    if (isNearlyZero(x[i], epsilon)) x[i] = 0.0;
    log(`x[${i}] = ${(b[i] - sum)} / ${base} = ${x[i]}`);
  }

  log("Foi encontrada apenas uma solução");
  return { type: SolutionType.UNIQUE, x, rankA, rankAug, det, steps };
}

function prettyPrintResult(res) {
  console.log("Tipo:", res.type);
  console.log(`rank(A)=${res.rankA}, rank([A|b])=${res.rankAug}`);
  if (res.det !== null) console.log(`det(A) ≈ ${res.det.toFixed(6)}`);

  switch (res.type) {
    case SolutionType.UNIQUE:
      console.log("x ≈ [" + res.x.map(v => v.toFixed(6)).join(", ") + "]");
      break;
    case SolutionType.INFINITE:
      console.log("O sistema admite infinitas soluções. ");
      break;
    case SolutionType.NONE:
      console.log("Sem resposta para este sistema");
      break;
  }

  console.log("\nPassos registrados:");
  res.steps.forEach(s => console.log("-", s));
}

function runExamples() {
  const A1 = [
    [2, 1, -1],
    [-3, -1, 2],
    [-2, 1, 2]
  ];
  const b1 = [8, -11, -3];

  const A2 = [
    [1, -2, 1],
    [2, -4, 2],
    [3, -6, 2]
  ];
  const b2 = [0, 0, 1];

  const A3 = [
    [1, 1, 1],
    [2, 2, 2],
    [3, 3, 3]
  ];
  const b3 = [6, 12, 18];

  [["Solução única", A1, b1],
   ["Sem solução", A2, b2],
   ["Infinitas soluções", A3, b3]].forEach(([title, A, b], idx) => {
    console.log(`\n--- Exemplo ${idx+1}: ${title} ---`);
    const res = gaussianElimination(A, b);
    prettyPrintResult(res);
  });
}

function main() {
  const rl = readline.createInterface({ input: process.stdin, output: process.stdout });
  console.log("==== Método de Eliminação de Gauss (JavaScript) ====");
  console.log("1) Rodar exemplos | 2) Inserir sistema manualmente | 3) Sair");
  rl.question("> ", (choice) => {
    if (choice.trim() === "1") {
      runExamples();
      rl.close();
    } else if (choice.trim() === "2") {
      rl.question('Informe n (ordem do sistema): ', (nstr) => {
        const n = parseInt(nstr);
        const A = [];
        const b = [];
        function askRow(i) {
          if (i >= n) {
            rl.question(`Vetor b (${n} valores): `, (line) => {
              const vals = line.trim().split(/\s+/).map(Number);
              if (vals.length !== n) {
                console.log("Erro: esperado", n, "valores.");
                rl.close();
                return;
              }
              for (let j = 0; j < n; j++) b[j] = vals[j];
              const res = gaussianElimination(A, b);
              prettyPrintResult(res);
              rl.close();
            });
            return;
          }
          rl.question(`A[${i},*]: `, (line) => {
            const vals = line.trim().split(/\s+/).map(Number);
            if (vals.length !== n) {
              console.log("Erro: esperado", n, "valores.");
              askRow(i);
            } else {
              A.push(vals);
              askRow(i + 1);
            }
          });
        }
        askRow(0);
      });
    } else {
      rl.close();
    }
  });
}

if (require.main === module) {
  main();
}

