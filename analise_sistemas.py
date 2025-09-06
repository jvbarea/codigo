import control as ct
import matplotlib.pyplot as plt

def plot_lgr_and_nyquist(transfer_function):
    """
    Gera e exibe o Lugar Geométrico das Raízes (LGR) e o Diagrama de Nyquist
    para uma dada função de transferência de malha aberta.

    Args:
        transfer_function: Um objeto de função de transferência da biblioteca 'control'.
    """
    # Define a figura e os eixos para os plots
    plt.figure(figsize=(12, 6))

    # --- Plot do Lugar Geométrico das Raízes (LGR) ---
    plt.subplot(1, 2, 1)  # Cria o primeiro subplot
    ct.root_locus(transfer_function, plot=True)
    plt.title('Lugar Geométrico das Raízes (LGR)')
    plt.xlabel('Eixo Real')
    plt.ylabel('Eixo Imaginário')
    plt.grid(True)

    # --- Plot do Diagrama de Nyquist ---
    plt.subplot(1, 2, 2)  # Cria o segundo subplot
    ct.nyquist_plot(transfer_function, plot=True)
    plt.title('Diagrama de Nyquist')
    plt.xlabel('Eixo Real')
    plt.ylabel('Eixo Imaginário')
    plt.grid(True)

    # Ajusta o layout para evitar sobreposição de títulos
    plt.tight_layout()

    # Exibe os gráficos
    plt.show()

# --- Exemplo de Uso ---

# Defina a função de transferência de malha aberta G(s)
# Exemplo 1: G(s) = k / (s * (s + 2))
# Numerador: [1] (corresponde a 'k' que a função root_locus varia)
# Denominador: s^2 + 2s + 0 -> [1, 2, 0]
numerator = [1]
denominator = [1, 2, 0]
G = ct.TransferFunction(numerator, denominator)

# Exemplo 2: G(s) = k * (s + 1) / (s^2 * (s + 4))
# Numerador: [1, 1]
# Denominador: s^3 + 4s^2 -> [1, 4, 0, 0]
# numerator_2 = [1, 1]
# denominator_2 = [1, 4, 0, 0]
# G = ct.TransferFunction(numerator_2, denominator_2)


# Chama a função para gerar os gráficos
plot_lgr_and_nyquist(G)