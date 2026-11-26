<div align="center">

# Análise Tempo-Frequência de ECG: Batimentos Normais vs. CVPs

**Análise Comparativa entre Contrações Ventriculares Prematuras e Batimentos Cardíacos Regulares via Transformada Wavelet Contínua (CWT)**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Licença: GPL v3](https://img.shields.io/badge/Licen%C3%A7a-GPLv3-blue.svg)](LICENSE)
[![Dataset: MIT-BIH](https://img.shields.io/badge/Dataset-MIT--BIH%20Arrhythmia-2E7D32)](https://physionet.org/content/mitdb/)
[![Testes](https://img.shields.io/badge/Testes-pytest-0A9EDC?logo=pytest&logoColor=white)](#executando-os-testes)

[English](README.md) · **Português (Brasil)**

</div>

---

<p align="center">
  <img src="docs/images/record_200_dashboard.png" alt="Painel de Análise Tempo-Frequência de ECG — Registro MIT-BIH 200" width="95%" />
</p>

## Descrição

As doenças cardiovasculares seguem entre as principais causas de mortalidade no mundo, tornando a caracterização precoce e precisa de arritmias em sinais eletrocardiográficos (ECG) um desafio central da engenharia biomédica.

Este repositório reúne o pipeline de processamento de sinais, ferramentas de visualização e resultados quantitativos do trabalho **“Análise Comparativa entre Contrações Ventriculares Prematuras e Batimentos Cardíacos Regulares via Transformada Wavelet”**, desenvolvido para a disciplina de **Análise de Sistemas Lineares** do curso de Engenharia de Computação da **UTFPR – Apucarana**.

Utilizando registros do **MIT-BIH Arrhythmia Database** (360 Hz), o projeto compara batimentos sinusais regulares (`N`) e Contrações Ventriculares Prematuras (`V` / CVPs / PVCs) sob quatro representações complementares:

- **Morfologia no Domínio do Tempo**: Formas de onda médias com faixas de ±1 desvio-padrão e métricas de amplitude pico a pico, RMS e energia.
- **Transformada Rápida de Fourier (FFT)**: Espectro global de magnitude, centroide espectral, frequência mediana e concentração de energia em baixas frequências (<10 Hz).
- **Transformada de Fourier de Tempo Curto (STFT)**: Espectrograma de potência em dB com janela fixa, evidenciando o compromisso tempo-frequência.
- **Transformada Wavelet Contínua (CWT)**: Escalograma de Morlet multirresolução, localizando com precisão frequência de pico, magnitude e instante relativo ao pico R.

---

## Principais Funcionalidades

- **Alinhamento Robusto de Batimentos**: Combina o detector XQRS da biblioteca `wfdb` com correspondência um-para-um por vizinho mais próximo (tolerância padrão de ±50 ms) frente às anotações `.atr` da PhysioNet, atingindo taxa de correspondência de 96%–100% (além do modo opcional `--use-reference`).
- **API Desacoplada de Processamento de Sinais**: Funções puras e testáveis (`compute_morphology`, `compute_fft`, `compute_stft`, `compute_cwt`, `compare_record`) separadas do carregamento de dados e da plotagem.
- **Relatórios Automatizados**: Gera gráficos prontos para relatório em PNG (painéis individuais + painel resumo 2×3) e exporta métricas estruturadas em `metrics_summary.json` e `metrics_summary.csv` dentro de `results/`.
- **Download Sob Demanda da Base**: Os arquivos brutos do MIT-BIH **não** ficam versionados no Git; registros ausentes são baixados automaticamente da PhysioNet para `db/` na primeira execução (ou previamente via `--download-only`).
- **Testado e Sustentável**: Suíte autossuficiente em `pytest` (não exige o download da base para rodar) cobrindo validação matemática, casos de borda, renderização de gráficos e execução via linha de comando.

---

## Metodologia

```mermaid
flowchart LR
    A["Registro MIT-BIH<br/>(.dat / .hea / .atr)"] --> B["Detecção QRS (XQRS)<br/>e Matching ±50 ms"]
    B --> C["Janelamento<br/>(±100 amostras ≈ 556 ms)"]
    C --> D["Média de Batimentos<br/>(Normal 'N' vs. CVP 'V')"]
    D --> E["Morfologia<br/>(P2P, RMS, Energia)"]
    D --> F["Espectro FFT<br/>(0–60 Hz)"]
    D --> G["Espectrograma STFT<br/>(Hann, 0–60 Hz)"]
    D --> H["Escalograma CWT Morlet<br/>(Escalas 1–127, 0–50 Hz)"]
    E & F & G & H --> I["Painéis + JSON / CSV<br/>(results/)"]
```

1. **Detecção QRS e Associação**: Os picos R são detectados automaticamente via `wfdb.processing.XQRS` no canal 0 (em geral derivação `MLII`) e pareados um-para-um com as anotações de batimento da PhysioNet dentro de ±50 ms (±18 amostras a 360 Hz), descartando marcadores de ritmo/ruído que não representam batimentos.
2. **Segmentação e Média por Classe**: Cada batimento válido é recortado em uma janela centrada no pico R (padrão ±100 amostras = 200 amostras ≈ 555,6 ms) e promediado por classe (`N` vs. `V`), atenuando ruído aleatório enquanto preserva a morfologia típica e a dispersão (±1 DP).
3. **Remoção de DC e Transformadas Espectrais**: Os sinais médios sem nível DC são analisados por FFT unilateral (0–60 Hz), STFT com janela de Hann (`nperseg=64`, `noverlap=48`, escala dB protegida contra `log(0)`) e CWT com wavelet-mãe de Morlet (`scales=1..127`, limitada a ≤50 Hz).

---

## Resultados Experimentais

Saída padrão do pipeline nos quatro registros representativos da base MIT-BIH (`python src/main.py`):

| Registro | Derivação | Batimentos (N / CVP) | Taxa Match XQRS | Centroide FFT N / CVP (Hz) | Energia <10 Hz N / CVP | Pico CWT N / CVP (Hz) | Mag. Pico CWT N / CVP |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **100** | MLII | 2.237 / 1 | 100,0% | 13,63 / 4,82 | 38,4% / 89,7% | 17,21 / 2,48 | 1,84 / 6,05 |
| **200** | MLII | 1.742 / 822 | 99,8% | 9,32 / 3,84 | 61,9% / 95,2% | 9,75 / 2,87 | 2,00 / 4,64 |
| **201** | MLII | 1.624 / 197 | 96,1% | 8,39 / 6,83 | 69,4% / 82,1% | 6,80 / 3,36 | 1,63 / 1,81 |
| **221** | MLII | 2.030 / 354 | 98,2% | 9,20 / 3,33 | 63,4% / 96,0% | 9,75 / 2,73 | 2,20 / 4,32 |

### Principais Conclusões

- **Deslocamento Espectral para Baixas Frequências**: Como as CVPs têm origem ectópica ventricular e condução mais lenta que o sistema His-Purkinje, seus complexos QRS alargados deslocam fortemente a energia espectral para frequências menores (centroides FFT caem de **8,4–13,6 Hz** para **3,3–6,8 Hz**).
- **Concentração Abaixo de 10 Hz**: Entre **82% e 96%** da energia espectral das CVPs concentra-se abaixo de 10 Hz, contra **38% a 69%** nos batimentos normais.
- **Localização Tempo-Frequência Superior com CWT**: Enquanto a STFT sofre o compromisso de janela fixa, a CWT de Morlet distingue com clareza tanto o pico QRS mais agudo e de maior frequência dos batimentos normais (~7–17 Hz centrado em 0 ms) quanto a crista intensa e alargada de baixa frequência das CVPs (~2,5–3,4 Hz, com magnitude de pico até 3,3× maior).

<p align="center">
  <img src="docs/images/record_200_cwt_scalogram.png" alt="Comparação de Escalogramas CWT Morlet — Registro MIT-BIH 200" width="90%" />
</p>

---

## Estrutura do Repositório

```text
ecg-wavelet-analysis/
├── db/                         # Registros MIT-BIH baixados sob demanda (ignorado no Git)
├── docs/
│   └── images/                 # Figuras selecionadas para a documentação
├── src/
│   ├── main.py                 # Ponto de entrada conveniente (python src/main.py)
│   └── ecg_analysis/
│       ├── __init__.py         # API pública do pacote
│       ├── __main__.py         # Execução como módulo (python -m ecg_analysis)
│       ├── entry.py            # Classe ECGEntry, download da PhysioNet, XQRS e janelamento
│       ├── analysis.py         # Cálculos morfológicos, FFT, STFT e CWT
│       ├── plotting.py         # Gráficos em Matplotlib e painel comparativo
│       └── cli.py              # Interface de linha de comando e exportação JSON/CSV
├── tests/
│   ├── conftest.py             # Fixture autossuficiente com registro WFDB sintético
│   ├── test_entry.py           # Testes de carregamento, download, matching e janelas
│   ├── test_analysis.py        # Testes espectrais e tempo-frequência (sintéticos e MIT-BIH)
│   └── test_plotting_and_cli.py# Testes de plotagem headless e CLI ponta a ponta
├── pyproject.toml              # Metadados do pacote, script de console e config do pytest
├── requirements.txt            # Dependências diretas de execução
├── README.md                   # Documentação em inglês (padrão)
├── README.pt-BR.md             # Documentação em português (este arquivo)
└── LICENSE                     # Licença GNU General Public License v3.0
```

---

## Como Começar

### Pré-requisitos

- **Python 3.10+**

### Instalação

```bash
git clone https://github.com/Paludeto/ecg-wavelet-analysis.git
cd ecg-wavelet-analysis

# Crie e ative um ambiente virtual (recomendado)
python -m venv .venv
# Windows (PowerShell):
.venv\Scripts\Activate.ps1
# Linux / macOS:
source .venv/bin/activate

# Instale as dependências de execução
pip install -r requirements.txt

# Ou instale em modo editável com dependências de teste (habilita o comando `ecg-analysis`)
pip install -e ".[dev]"
```

---

## Como Usar

### Interface de Linha de Comando (CLI)

Execute o estudo comparativo padrão (registros `100`, `200`, `201` e `221`). Registros ausentes são baixados automaticamente da PhysioNet para `db/` na primeira execução, e as figuras e métricas são salvas em `results/`:

```bash
python src/main.py
```

Outros comandos úteis:

```bash
# Baixar apenas os 4 registros padrão para db/ sem executar a análise
python src/main.py --download-only

# Baixar todos os 48 registros da base MIT-BIH Arrhythmia para db/
python src/main.py --download-only --records all

# Listar os registros locais já em cache e suas contagens de batimentos N / V
python src/main.py --list-records

# Analisar registros específicos com janela maior e pasta de saída personalizada
python src/main.py --records 106 119 200 208 233 --window 120 --output-dir results/alto_cvp

# Exibir gráficos interativamente além de salvá-los em disco
python src/main.py --records 200 --show

# Rodar estritamente offline (falha em vez de baixar se o registro não estiver em db/)
python src/main.py --records 200 --no-download

# Utilizar diretamente as posições de referência (.atr) da PhysioNet em vez do XQRS
python src/main.py --records 200 221 --use-reference

# Se instalado via `pip install -e .`, também é possível usar o comando direto:
ecg-analysis --records 200 221
```

#### Opções da CLI

| Flag | Padrão | Descrição |
| :--- | :--- | :--- |
| `--records` | `100 200 201 221` | Um ou mais IDs de registros MIT-BIH, ou `all` para todos os 48 registros |
| `--db-dir` | `db` | Caminho para o diretório local de cache da base MIT-BIH |
| `--output-dir` | `results` | Diretório de saída para figuras PNG, `metrics_summary.json` e `metrics_summary.csv` |
| `--window` | `100` | Meia-janela em amostras ao redor do pico R (`2 * window` no total) |
| `--tolerance-ms` | `50.0` | Tolerância (ms) no pareamento entre picos XQRS e anotações `.atr` |
| `--wavelet` | `morl` | Wavelet-mãe para a CWT (qualquer wavelet contínua suportada pelo PyWavelets) |
| `--max-freq-fft` | `60.0` | Limite superior de frequência (Hz) para FFT e STFT |
| `--max-freq-cwt` | `50.0` | Limite superior de frequência (Hz) para o escalograma CWT |
| `--normal-symbol` | `N` | Símbolo de anotação para batimentos regulares |
| `--arrhythmia-symbol` | `V` | Símbolo de anotação para batimentos arrítmicos (CVP / PVC) |
| `--use-reference` | `False` | Usa diretamente as posições `.atr` de referência em vez da detecção XQRS |
| `--download-only` | `False` | Baixa os `--records` solicitados da PhysioNet para `--db-dir` e encerra |
| `--no-download` | `False` | Desativa o download automático da PhysioNet quando faltarem registros locais |
| `--overwrite-db` | `False` | Baixa novamente registros já existentes em cache (com `--download-only`) |
| `--show` | `False` | Exibe os gráficos interativamente na tela |
| `--no-save` | `False` | Imprime as métricas sem gravar arquivos em disco |
| `--list-records` | `False` | Lista os registros em cache local com contagem de batimentos e encerra |

### API Python

```python
from ecg_analysis import (
    ECGEntry,
    compare_record,
    plot_comparison_dashboard,
)

# Carrega o registro MIT-BIH 200 e compara batimentos Normais ('N') vs. CVP ('V')
entry = ECGEntry(200)
comparison = compare_record(entry, window_samples=100, wavelet="morl")

print(f"Pico CWT Normal: {comparison.normal.cwt.peak_freq_hz:.2f} Hz")
print(f"Pico CWT CVP:    {comparison.arrhythmia.cwt.peak_freq_hz:.2f} Hz")

# Salva o painel comparativo 2x3
plot_comparison_dashboard(comparison, save_path="results/record_200_dashboard.png")
```

---

## Executando os Testes

```bash
pytest
```

A suíte de testes valida o carregamento da base MIT-BIH, pareamento XQRS com tolerância, tratamento de janelas em bordas do sinal, recuperação exata em sinais sintéticos (senoide e pulso localizado) para FFT/CWT/STFT, validação fisiológica em dados reais de ECG, geração headless de figuras e execução ponta a ponta da CLI.

---

## Autores

- **Gabriel Paludeto** — [paludeto@alunos.utfpr.edu.br](mailto:paludeto@alunos.utfpr.edu.br)
- **Gabriel Oliveira de Jesus** — [gabrieljesus@alunos.utfpr.edu.br](mailto:gabrieljesus@alunos.utfpr.edu.br)
- **Julia Romanetto dos Santos** — [juliaromanetto@alunos.utfpr.edu.br](mailto:juliaromanetto@alunos.utfpr.edu.br)

## Referências

- Moody, G. B., & Mark, R. G. (2001). *The impact of the MIT-BIH Arrhythmia Database*. IEEE Engineering in Medicine and Biology Magazine, 20(3), 45–50. [PhysioNet MIT-BIH](https://physionet.org/content/mitdb/)
- Hall, J. E. (2017). *Guyton and Hall Textbook of Medical Physiology* (13ª ed.). Elsevier.
- Reis, H. J. L., et al. (2013). *ECG: Manual Prático de Eletrocardiograma*. Atheneu.

## Licença

Este projeto é distribuído sob a licença **GNU General Public License v3.0** — consulte o arquivo [LICENSE](LICENSE) para mais detalhes.
