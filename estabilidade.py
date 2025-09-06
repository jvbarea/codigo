import control as ct
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

def build_routh_array(poly_coeffs):
    """
    Constrói manualmente a matriz (tabela) de Routh-Hurwitz.

    Args:
        poly_coeffs: Lista de coeficientes simbólicos do polinômio.

    Returns:
        Uma lista de listas representando a tabela de Routh.
    """
    n = len(poly_coeffs)
    routh_array = [[sp.S(0)] * ((n + 1) // 2) for _ in range(n)]

    # Preenche as duas primeiras linhas
    for i in range((n + 1) // 2):
        if 2 * i < n:
            routh_array[0][i] = poly_coeffs[2 * i]
        if 2 * i + 1 < n:
            routh_array[1][i] = poly_coeffs[2 * i + 1]

    # Calcula as linhas restantes
    for i in range(2, n):
        # Caso especial: elemento pivô é zero
        if routh_array[i - 1][0] == 0:
            # Substitui o zero por um pequeno epsilon simbólico para evitar divisão por zero
            epsilon = sp.symbols('epsilon', real=True, positive=True)
            routh_array[i - 1][0] = epsilon

        for j in range((n - 1) // 2):
            b1 = routh_array[i - 1][0]
            c1 = routh_array[i - 2][0]
            
            b2 = routh_array[i - 1][j + 1] if (j + 1) < len(routh_array[i-1]) else 0
            c2 = routh_array[i - 2][j + 1] if (j + 1) < len(routh_array[i-2]) else 0
            
            # Determinante para o novo elemento
            det = c1 * b2 - b1 * c2
            if b1 != 0:
                routh_array[i][j] = det / b1
            else:
                 routh_array[i][j] = sp.S(0)


    return routh_array

def find_k_stability_range(transfer_function):
    """
    Calcula o intervalo do ganho k para estabilidade usando o Critério de Routh-Hurwitz.
    
    Args:
        transfer_function: Um objeto de função de transferência (com k=1).
    """
    print("\n[3] Análise de Estabilidade para o Ganho k:")
    
    k = sp.symbols('k', real=True, positive=True)
    s = sp.symbols('s')

    num = transfer_function.num[0][0]
    den = transfer_function.den[0][0]

    # Constrói a equação característica: den(s) + k * num(s) = 0
    # Garante que os coeficientes sejam tratados como objetos sympy
    num_sym = [sp.S(c) for c in num]
    den_sym = [sp.S(c) for c in den]
    
    # Adiciona zeros à esquerda se os polinômios tiverem tamanhos diferentes
    if len(num_sym) < len(den_sym):
        num_sym = [0] * (len(den_sym) - len(num_sym)) + num_sym
        
    char_poly_coeffs = [d + k * n for d, n in zip(den_sym, num_sym)]
    
    # Remove zeros à esquerda
    first_nonzero = next((i for i, c in enumerate(char_poly_coeffs) if c != 0), len(char_poly_coeffs))
    char_poly_coeffs = char_poly_coeffs[first_nonzero:]

    char_poly = sum(c * s**i for i, c in enumerate(reversed(char_poly_coeffs)))
    
    print(f"    Equação Característica: {char_poly} = 0")

    try:
        routh_array = build_routh_array(char_poly_coeffs)
        first_column = [row[0] for row in routh_array if row[0] is not sp.S(0)]
        
        print("    Primeira coluna da Tabela de Routh:")
        for item in first_column:
            # Simplifica a expressão para melhor visualização
            print(f"      {sp.simplify(item)}")

        # Resolve as inequações para estabilidade (todos na primeira coluna > 0)
        conditions = [sp.Gt(elem, 0) for elem in first_column]
        stability_range = sp.solve(conditions, k, domain=sp.S.Reals)
        
        if stability_range:
            print(f"\n    -> O sistema é estável para k no intervalo: {stability_range}")
        else:
            print("\n    -> Não foi encontrado um intervalo de k para estabilidade ou o sistema é sempre estável/instável.")

    except Exception as e:
        print(f"\n    Não foi possível calcular o intervalo de estabilidade com Routh-Hurwitz: {e}")


def analyze_stability(transfer_function):
    """
    Analisa e imprime a estabilidade de um sistema em malha aberta e fechada.

    Args:
        transfer_function: Um objeto de função de transferência da biblioteca 'control'.
    """
    print("-" * 50)
    print("Análise de Estabilidade")
    print("-" * 50)

    print("\n[1] Estabilidade em Malha Aberta:")
    open_loop_poles = transfer_function.poles()
    is_stable_ol = all(np.real(p) < 0 for p in open_loop_poles)
    
    print(f"    Polos de malha aberta: {open_loop_poles}")
    if is_stable_ol:
        print("    -> O sistema em malha aberta é ESTÁVEL.")
    else:
        print("    -> O sistema em malha aberta é INSTÁVEL (ou marginalmente estável).")

    print("\n[2] Estabilidade em Malha Fechada (para k=1):")
    
    try:
        gm, pm, _, _ = ct.margin(transfer_function)
        print(f"    Margem de Ganho (MG): {gm:.2f}")
        print(f"    Margem de Fase (MF): {pm:.2f} graus")
        if gm > 1 and pm > 0:
            print("    -> O sistema em malha fechada é ESTÁVEL para k=1.")
        else:
            print("    -> O sistema em malha fechada é INSTÁVEL para k=1.")
    except Exception as e:
        print(f"    Não foi possível calcular as margens de estabilidade: {e}")
        
    print("-" * 50)


def analyze_and_plot(transfer_function):
    """
    Gera o LGR, o Diagrama de Nyquist e analisa a estabilidade.

    Args:
        transfer_function: Um objeto de função de transferência da biblioteca 'control'.
    """
    analyze_stability(transfer_function)
    find_k_stability_range(transfer_function)

    plt.figure(figsize=(12, 6))

    plt.subplot(1, 2, 1)
    ct.root_locus(transfer_function, plot=True)
    plt.title('Lugar Geométrico das Raízes (LGR)')
    plt.xlabel('Eixo Real')
    plt.ylabel('Eixo Imaginário')
    plt.grid(True)

    plt.subplot(1, 2, 2)
    k_critical_margin, _, _, _ = ct.margin(transfer_function)
    ct.nyquist_plot(transfer_function, label='k=1')
    if np.isfinite(k_critical_margin) and k_critical_margin > 0 and k_critical_margin < 1e6:
      ct.nyquist_plot(transfer_function * k_critical_margin, label=f'k_critico ≈ {k_critical_margin:.2f}')
    plt.legend()
    plt.title('Diagrama de Nyquist')
    plt.xlabel('Eixo Real')
    plt.ylabel('Eixo Imaginário')
    plt.grid(True)

    plt.tight_layout()
    plt.show()

# --- Exemplo de Uso ---

# Defina a função de transferência de malha aberta G(s) sem o k
# Exemplo clássico: G(s) = K / (s * (s+2) * (s+4))
# Equação característica: s^3 + 6s^2 + 8s + K = 0
# Faixa estável: 0 < K < 48
numerator = [1]
# numerator = [1, 2] # b
# numerator = [1, 1] # c
# numerator = [1, 4, 3] # d
# numerator = [1, 2.5] # prova 1
# numerator = [1] # prec 2020
# numerator = [1, 0] # prec 2020
# numerator = [1, 4, 3] # estudo direcao
# numerator = [1, 6, 10] # ultima lista 3

# denominator = [1, 6, 8, 0] Teste Gemini
# denominator = [1, 1, -2] b Nyquist P2
# denominator = [1, 5, 9, 5] # Exemplo 1 da Lista 3
# denominator = [1, 6, 13, 10] # Exemplo 1 da Lista 3 com polo em -2
# denominator = [1, 7, 17, 15] # Exemplo 1 da Lista 3 com polo em -3
# denominator = [1, 4, 7, -4, -8] # site 1
# denominator = [1, 7, 16, 10] # b
# denominator = [1, 9, 0, 0] # c
# denominator = [1, 0, 0, 0] # d
# denominator = [1, 6, 15, 18, 10] # prova 1
# denominator = [1, 38, 405, 900, 0] # prec 2020
# denominator = [1, 4, 1] # prec 2020
# denominator = [1, 0, 0, 0] # estudo direcao
# denominator = [1, 4, 4, 0] # estudo direcao
# denominator = [1, 2, 10] # ultima lista 3
denominator = [1, 8, 34, 112, 85] # p1 2021
# denominator = [1, 0 , -1] # p1 2021

G = ct.TransferFunction(numerator, denominator)

analyze_and_plot(G)
