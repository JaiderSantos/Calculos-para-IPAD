"""Catálogo de funciones (sin dependencias pesadas): sirve para ayuda,
autocompletado y panel de funciones de la interfaz."""

# (categoría, nombre, firma, descripción)
CATALOG = [
    # ---------------- Construcción ----------------
    ("Construcción", "Matrix", "Matrix([[a,b],[c,d]])", "Crea una matriz (también basta escribir [[a,b],[c,d]])."),
    ("Construcción", "eye", "eye(n)", "Matriz identidad n×n."),
    ("Construcción", "zeros", "zeros(m, n)", "Matriz nula m×n."),
    ("Construcción", "ones", "ones(m, n)", "Matriz de unos m×n."),
    ("Construcción", "diag", "diag(a, b, c, ...)", "Matriz diagonal (o diagonal por bloques)."),
    ("Construcción", "sym", "sym(a, m, n)", "Matriz simbólica m×n con entradas a11, a12, ..."),
    ("Construcción", "random_matrix", "random_matrix(m, n, lo, hi)", "Matriz entera aleatoria."),
    ("Construcción", "hstack", "hstack(A, B, ...)", "Pega matrices horizontalmente (matriz aumentada [A | b])."),
    ("Construcción", "vstack", "vstack(A, B, ...)", "Apila matrices verticalmente."),
    # ---------------- Operaciones básicas ----------------
    ("Matrices", "transpose", "transpose(A)  ó  A^T", "Transpuesta."),
    ("Matrices", "dagger", "dagger(A)", "Adjunta hermítica (transpuesta conjugada)."),
    ("Matrices", "trace", "trace(A)", "Traza."),
    ("Matrices", "det", "det(A)", "Determinante (simbólico o numérico)."),
    ("Matrices", "inv", "inv(A)  ó  A^-1", "Inversa."),
    ("Matrices", "pinv", "pinv(A)", "Pseudoinversa de Moore–Penrose."),
    ("Matrices", "adjugate", "adjugate(A)", "Matriz adjunta clásica (transpuesta de cofactores)."),
    ("Matrices", "cofactor_matrix", "cofactor_matrix(A)", "Matriz de cofactores."),
    ("Matrices", "minor", "minor(A, i, j)", "Menor M_ij (índices desde 1)."),
    ("Matrices", "cofactor", "cofactor(A, i, j)", "Cofactor C_ij (índices desde 1)."),
    ("Matrices", "kron", "kron(A, B)", "Producto de Kronecker."),
    ("Matrices", "hadamard", "hadamard(A, B)", "Producto elemento a elemento."),
    ("Matrices", "commutator", "commutator(A, B)", "Conmutador [A,B] = AB − BA."),
    ("Matrices", "expm", "expm(A)  ó  exp(A)", "Exponencial matricial e^A."),
    ("Matrices", "norm", "norm(x, p)", "Norma de vector (p=2 por defecto, p=1, oo) o de matriz (Frobenius por defecto)."),
    # ---------------- Sistemas / reducción ----------------
    ("Sistemas y reducción", "rref", "rref(A)", "Forma escalonada reducida y columnas pivote."),
    ("Sistemas y reducción", "echelon", "echelon(A)", "Forma escalonada (por filas)."),
    ("Sistemas y reducción", "solve", "solve(A, b)  ó  solve(ecs, vars)", "Resuelve Ax=b (con parámetros libres si hay infinitas soluciones) o ecuaciones generales."),
    ("Sistemas y reducción", "lu", "lu(A)", "Descomposición PA = LU."),
    ("Sistemas y reducción", "qr", "qr(A)", "Descomposición A = QR."),
    ("Sistemas y reducción", "cholesky", "cholesky(A)", "A = L·Lᵀ (A simétrica definida positiva)."),
    ("Sistemas y reducción", "rank", "rank(A)", "Rango."),
    ("Sistemas y reducción", "nullity", "nullity(A)", "Nulidad (dim del núcleo)."),
    # ---------------- Subespacios ----------------
    ("Subespacios", "nullspace", "nullspace(A)", "Base del núcleo (espacio nulo)."),
    ("Subespacios", "colspace", "colspace(A)", "Base del espacio columna (imagen)."),
    ("Subespacios", "rowspace", "rowspace(A)", "Base del espacio fila."),
    ("Subespacios", "left_nullspace", "left_nullspace(A)", "Base del núcleo izquierdo (núcleo de Aᵀ)."),
    ("Subespacios", "ortho_complement", "ortho_complement(v1, v2, ...)", "Base del complemento ortogonal del subespacio generado."),
    ("Subespacios", "basis", "basis(v1, v2, ...)", "Base del subespacio generado por los vectores."),
    ("Subespacios", "is_independent", "is_independent(v1, v2, ...)", "¿Son linealmente independientes?"),
    # ---------------- Espectral ----------------
    ("Valores propios", "charpoly", "charpoly(A)", "Polinomio característico det(A − λI), y su factorización."),
    ("Valores propios", "eigenvals", "eigenvals(A)", "Valores propios con multiplicidad algebraica."),
    ("Valores propios", "eigenvects", "eigenvects(A)", "Vectores propios por cada valor propio."),
    ("Valores propios", "diagonalize", "diagonalize(A)", "A = P·D·P⁻¹ (P, D = diagonalize(A))."),
    ("Valores propios", "jordan", "jordan(A)", "Forma canónica de Jordan: A = P·J·P⁻¹."),
    ("Valores propios", "singular_values", "singular_values(A)", "Valores singulares (simbólicos)."),
    ("Valores propios", "svd", "svd(A)", "SVD numérica: A = U·Σ·Vᵀ."),
    ("Valores propios", "is_diagonalizable", "is_diagonalizable(A)", "¿Es diagonalizable?"),
    ("Valores propios", "is_symmetric", "is_symmetric(A)", "¿Es simétrica?"),
    ("Valores propios", "is_orthogonal", "is_orthogonal(A)", "¿Es ortogonal (QᵀQ = I)?"),
    ("Valores propios", "is_positive_definite", "is_positive_definite(A)", "¿Es definida positiva?"),
    ("Valores propios", "is_invertible", "is_invertible(A)", "¿Es invertible?"),
    # ---------------- Vectores ----------------
    ("Vectores", "dot", "dot(u, v)", "Producto punto."),
    ("Vectores", "inner", "inner(u, v)", "Producto interno hermítico ⟨u|v⟩ = u†v."),
    ("Vectores", "cross", "cross(u, v)", "Producto cruz (3D)."),
    ("Vectores", "outer", "outer(u, v)", "Producto exterior u·vᵀ."),
    ("Vectores", "triple", "triple(a, b, c)", "Producto triple escalar a·(b×c)."),
    ("Vectores", "normalize", "normalize(v)", "Vector unitario."),
    ("Vectores", "proj", "proj(u, v)", "Proyección de u sobre v (o sobre el espacio columna si v es matriz)."),
    ("Vectores", "angle", "angle(u, v)", "Ángulo entre vectores (radianes)."),
    ("Vectores", "distance", "distance(u, v)", "Distancia ‖u − v‖."),
    ("Vectores", "gram_schmidt", "gram_schmidt(v1, v2, ..., True)", "Ortogonaliza (True al final → ortonormaliza)."),
    ("Vectores", "are_orthogonal", "are_orthogonal(u, v)", "¿Son ortogonales?"),
    # ---------------- Cálculo vectorial ----------------
    ("Cálculo", "gradient", "gradient(f, [x,y,z])", "Gradiente."),
    ("Cálculo", "divergence", "divergence(F, [x,y,z])", "Divergencia."),
    ("Cálculo", "curl", "curl(F, [x,y,z])", "Rotacional (3D)."),
    ("Cálculo", "jacobian", "jacobian(F, [x,y])", "Matriz jacobiana."),
    ("Cálculo", "hessian", "hessian(f, [x,y])", "Matriz hessiana."),
    ("Cálculo", "diff", "diff(expr, x)", "Derivada (también de matrices, entrada por entrada)."),
    ("Cálculo", "integrate", "integrate(expr, x)", "Integral (también de matrices)."),
    ("Cálculo", "limit", "limit(expr, x, a)", "Límite."),
    # ---------------- Ecuaciones diferenciales ----------------
    ("Ecuaciones diferenciales", "dsolve", "dsolve(ec, y(x), ics={y(0): 1})", "Resuelve una EDO (o un sistema). Escribe la derivada como diff(y(x), x, 2). ics = condiciones iniciales."),
    ("Ecuaciones diferenciales", "ode_system", "ode_system(A)  ó  ode_system(A, X0)", "Resuelve el sistema lineal X' = A·X con e^{At} (X0 = condición inicial en t=0)."),
    # ---------------- Álgebra simbólica ----------------
    ("Simbólico", "simplify", "simplify(x)", "Simplifica (escalares o matrices)."),
    ("Simbólico", "expand", "expand(x)", "Expande."),
    ("Simbólico", "factor", "factor(x)", "Factoriza."),
    ("Simbólico", "subs", "subs(x, a, valor)", "Sustituye a por valor."),
    ("Simbólico", "N", "N(x, dígitos)", "Aproximación decimal."),
    ("Simbólico", "Eq", "Eq(lado1, lado2)", "Ecuación (para solve)."),
    ("Simbólico", "real", "real(x, y, ...)", "Declara símbolos reales (declarar ANTES de usar)."),
    ("Simbólico", "positive", "positive(x, ...)", "Declara símbolos reales positivos."),
    ("Simbólico", "complex_symbols", "complex_symbols(z, ...)", "Declara símbolos complejos."),
    ("Simbólico", "sqrt", "sqrt(x)", "Raíz cuadrada."),
    ("Simbólico", "sin", "sin, cos, tan, exp, log, ...", "Funciones elementales."),
    # ---------------- Gráficas ----------------
    ("Gráficas", "plot", "plot(f, [x,a,b])  ó  plot([f,g], [x,a,b])", "Gráfica de una o varias funciones y=f(x). Admite parámetros: plot(a*sin(x),[x,-5,5],a=2)."),
    ("Gráficas", "plot_param", "plot_param([x(t),y(t)], [t,a,b])", "Curva paramétrica 2D, o 3D con tres componentes."),
    ("Gráficas", "plot3d", "plot3d(f, [x,a,b], [y,c,d])", "Superficie z=f(x,y) (interactiva: arrastra para girar)."),
    ("Gráficas", "contour", "contour(f, [x,a,b], [y,c,d])", "Curvas de nivel de f(x,y)."),
    ("Gráficas", "implicit", "implicit(f, [x,a,b], [y,c,d])", "Curva implícita f(x,y)=0 (también Eq(lado1, lado2))."),
    ("Gráficas", "field", "field([P,Q], [x,a,b], [y,c,d])", "Campo vectorial 2D (flechas coloreadas por magnitud); con 3 componentes y 3 rangos, campo 3D."),
    ("Gráficas", "stream", "stream([P,Q], [x,a,b], [y,c,d])", "Líneas de campo (curvas integrales) de un campo 2D."),
    ("Gráficas", "plot_vectors", "plot_vectors(v1, v2, ...)", "Dibuja vectores 2D/3D desde el origen (con una matriz, dibuja sus columnas)."),
    ("Gráficas", "linear_map", "linear_map(A)", "Efecto de una matriz 2×2 sobre el plano: cuadrado unidad, rejilla, A·e₁, A·e₂ y autovectores reales."),
]

# Alias en español -> nombre canónico
ALIASES = {
    "traza": "trace", "transpuesta": "transpose", "inversa": "inv", "rango": "rank",
    "nulidad": "nullity", "autovalores": "eigenvals", "autovectores": "eigenvects",
    "diagonalizar": "diagonalize", "nucleo": "nullspace", "imagen": "colspace",
    "espacio_fila": "rowspace", "escalonada": "rref", "resolver": "solve",
    "producto_punto": "dot", "producto_cruz": "cross", "norma": "norm",
    "normalizar": "normalize", "proyeccion": "proj", "angulo": "angle",
    "distancia": "distance", "polinomio_caracteristico": "charpoly",
    "determinante": "det", "identidad": "eye", "ceros": "zeros", "unos": "ones",
    "gradiente": "gradient", "divergencia": "divergence", "rotacional": "curl",
    "jacobiana": "jacobian", "hessiana": "hessian", "derivar": "diff",
    "integrar": "integrate", "simplificar": "simplify", "expandir": "expand",
    "factorizar": "factor", "graficar": "plot", "graficar_param": "plot_param", "graficar3d": "plot3d",
    "contorno": "contour", "implicita": "implicit", "campo": "field", "lineas_de_campo": "stream",
    "graficar_vectores": "plot_vectors", "transformacion": "linear_map", "adjunta": "adjugate", "resolver_edo": "dsolve", "sistema_lineal": "ode_system",
}

COMMANDS = [
    ("Comandos", "help", "help  /  help det", "Ayuda general o de una función."),
    ("Comandos", "clear", "clear  /  clear A B", "Borra variables (todas o las indicadas)."),
    ("Comandos", "cls", "cls", "Limpia la pantalla de salida."),
]

SYNTAX_HELP = """\
SINTAXIS
  A = [[1,2],[3,4]]        matriz 2×2 (filas entre corchetes)
  v = [1,2,3]              vector columna        w = [[1,2,3]]   vector fila
  A = [[a,b],[c,d]]        entradas simbólicas (a, b, c, d se crean solos)
  A*B   A+B   2*A   A^2   A^-1   A^T      operaciones (A*B es producto matricial)
  A[0,1]   A[:,0]   A[0,:]                 índices desde 0 (como Python)
  A[0,1] = x**2                            modifica una entrada
  P, D = diagonalize(A)                    asigna varios resultados a la vez
  expr;                                    el punto y coma final silencia la salida
  ans                                      último resultado
  Varias instrucciones:  A=[[1,2],[3,4]]; B=A^2; det(B)
CONSTANTES: pi, E (número de Euler), I (unidad imaginaria), oo (infinito), λ (o escribe lambda)
Los símbolos desconocidos son variables reales (se pueden cambiar a complejos en Opciones).
"""
