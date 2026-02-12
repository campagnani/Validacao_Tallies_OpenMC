import openmc
import numpy as np
import os
from datetime import datetime


simu = True




# Criar pasta e mudar para a pasta criada:
def mkdir(nome="teste_sem_nome",data=True,voltar=False):
    if (voltar==True):
        os.chdir("../")
    if (data==True):
        agora = datetime.now()
        nome = agora.strftime(nome+"_%Y%m%d_%H%M%S")
    if not os.path.exists(nome):
        os.makedirs(nome)
    os.chdir(nome)




# Mudar para a pasta
def chdir(nome=None):
    if (nome != None):
        os.chdir(nome)
    else:
        diretorio_atual = os.getcwd()
        diretorios = [diretorio for diretorio in os.listdir(diretorio_atual) if os.path.isdir(os.path.join(diretorio_atual, diretorio))]

        data_mais_recente = 0
        pasta_mais_recente = None

        for diretorio in diretorios:
            data_criacao = os.path.getctime(os.path.join(diretorio_atual, diretorio))
            if data_criacao > data_mais_recente:
                data_mais_recente = data_criacao
                pasta_mais_recente = diretorio

        if pasta_mais_recente:
            os.chdir(os.path.join(diretorio_atual, pasta_mais_recente))
            print("Diretório mais recente encontrado:", pasta_mais_recente)
        else:
            print("Não foi possível encontrar um diretório mais recente.")



mkdir("resultados", data=True, voltar=False)

class simuSimples:
    def __init__(self):
        self.materiais()
        self.geometria()
        self.configuracoes()
        self.contagens()


    def materiais(self):
        ##################### Materiais
        
        # Iodeto de Sódio (NaI)
        self.m_nai = openmc.Material(name='NaI')
        self.m_nai.add_element('Na', 1)
        self.m_nai.add_element('I', 1)
        self.m_nai.set_density('g/cm3', 3.67)

        # Iodeto de Cásio (CsI)
        self.m_csi = openmc.Material(name='CsI')
        self.m_csi.add_nuclide('Cs133', 0.5)
        self.m_csi.add_nuclide('I127', 0.5)
        self.m_csi.set_density('g/cm3', 4.51)


        self.materials = openmc.Materials([self.m_nai, self.m_csi])



    def geometria(
            self,
            ##################### Geometria
            r_cyl = 2.0,
            h_cyl = 5.0,
            void_r = 100,
            fonte_distancia = 10,
            fonte_intensidade = 1000,
            fonte_energia = 662e3
            ):

        self.r_cyl = r_cyl
        self.h_cyl = h_cyl
        
        # Detector: cilindro de Raio=r_cyl e Altura=h_cyl com face em (0,0,0)
        cyl_surf = openmc.ZCylinder(r=r_cyl)
        top_surf = openmc.ZPlane(z0=0)
        bot_surf = openmc.ZPlane(z0=-h_cyl)

        # Esfera de fronteira do universo
        void_surf = openmc.Sphere(r=void_r, boundary_type='vacuum')

        # Regiões
        region_det = -cyl_surf & -top_surf & +bot_surf
        region_void = +cyl_surf | +top_surf | -bot_surf
        region_void &= -void_surf  # Contido na esfera de fronteira

        # Células
        self.cell_det = openmc.Cell(region=region_det, fill=self.m_csi)
        cell_void = openmc.Cell(region=region_void, fill=None) # None = vácuo

        self.geometry = openmc.Geometry([self.cell_det, cell_void])

        # Fontes
        # Fonte Pontual no vácuo a 10cm do detector com energia de 662 keV (Cs-137)
        self.fonte =  openmc.Source(
            space = openmc.stats.Point((0, 0, fonte_distancia)),
            angle = openmc.stats.Isotropic(),
            energy = openmc.stats.Discrete([fonte_energia], [1]), # energia em eV
            particle = 'photon',
            strength = fonte_intensidade)
        


    def configuracoes(self,particles=1000,batches=100):



        ##################### Configurações
        self.settings = openmc.Settings()
        self.settings.particles = particles
        self.settings.batches = batches
        self.settings.run_mode = 'fixed source'
        self.settings.source = self.fonte




    def contagens(
            self,
            get=False,
            energia_ini=5e3,
            energia_fin=2e6,
            qtd_canais=2**12
            ):



        if get==False:

            ##################### Tallies 
            self.tallies = openmc.Tallies()


            # Filtro de Energia para ambos tallies
            intervalo_energia = np.linspace(energia_ini, energia_fin, qtd_canais)

            #### fluxo
            f_tally = openmc.Tally(name='espectro_fluxo')

            # Filtro da célula do detector
            f_tally.filters = [openmc.CellFilter(self.cell_det)]

            # Filtro de Energia
            f_tally.filters.append(openmc.EnergyFilter(intervalo_energia))

            # Score
            f_tally.scores = ['flux']

            #Adicionar a lista de tallies
            self.tallies.append(f_tally)



            #### pulse-height
            ph_tally = openmc.Tally(name='espectro_pulso')

            # Filtro da célula do detector
            ph_tally.filters = [openmc.CellFilter(self.cell_det)]

            # Filtro de Energia
            ph_tally.filters.append(openmc.EnergyFilter(intervalo_energia))

            # Score
            ph_tally.scores = ['pulse-height']

            #Adicionar a lista de tallies
            self.tallies.append(ph_tally)


        else:

            # Carregar Statepoint
            sp = openmc.StatePoint(f'statepoint.{self.settings.batches}.h5')

            # Resgatar os Tallies pelos nomes
            t_fluxo = sp.get_tally(name='espectro_fluxo')
            t_pulso = sp.get_tally(name='espectro_pulso')


            # Processar os dados para plotagem

            ## Pegar os bins de energia (são os mesmos para ambos, pois usamos a mesma lista)
            energy_filter = t_pulso.find_filter(openmc.EnergyFilter)
            energy_bins = energy_filter.bins
            # Verifica se os bins vieram como pares (2D) ou bordas (1D) e calcula o centro
            if energy_bins.ndim == 2:
                # Caso: [[E_min, E_max], [E_min, E_max], ...]
                energy_mid = np.mean(energy_bins, axis=1)
                largura_bins = energy_bins[:, 1] - energy_bins[:, 0]
            else:
                # Caso: [E0, E1, E2, ...]
                energy_mid = (energy_bins[:-1] + energy_bins[1:]) / 2
                largura_bins = np.diff(energy_bins)

            ## Extrair a média e o desvio padrão
            vol_detector = np.pi * (self.r_cyl**2) * self.h_cyl
            fluxo_val = t_fluxo.mean.flatten()/vol_detector
            fluxo_unc = t_fluxo.std_dev.flatten()/vol_detector

            pulso_val = t_pulso.mean.flatten()
            pulso_unc = t_pulso.std_dev.flatten()

            return energy_mid, largura_bins, fluxo_val, fluxo_unc, pulso_val, pulso_unc



    def simu(self):
        if simu:
            # Gerar arquivos XML
            self.materials.export_to_xml()
            self.geometry.export_to_xml()
            self.settings.export_to_xml()
            self.tallies.export_to_xml()
            
            # Executar simulações
            openmc.run()



vetor_energy_mid      = []
vetor_largura_bins    = []
vetor_fluxo_val       = []
vetor_fluxo_unc       = []
vetor_pulso_val       = []
vetor_pulso_unc       = []

for h_cly in [10, 5, 2.5, 1, 0.5, 0.25]:

    simuSimple = simuSimples()
    simuSimple.geometria(h_cyl=h_cly)
    simuSimple.configuracoes(particles=1000000,batches=100)
    simuSimple.contagens(energia_fin=0.8e6)
    simuSimple.simu()

    energy_mid, largura_bins, fluxo_val, fluxo_unc, pulso_val, pulso_unc = simuSimple.contagens(get=True)

    vetor_energy_mid.append(energy_mid)
    vetor_largura_bins.append(largura_bins)
    vetor_fluxo_val.append(fluxo_val)
    vetor_fluxo_unc.append(fluxo_unc)
    vetor_pulso_val.append(pulso_val)
    vetor_pulso_unc.append(pulso_unc)

#def plot():
    import matplotlib.pyplot as plt

    # Plotagem
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 12), sharex=True)

    ax1.step(energy_mid, pulso_val, where='mid', color='red', label='Pulse Height (Energia Depositada)')
    ax1.fill_between(energy_mid, pulso_val - pulso_unc, pulso_val + pulso_unc, step='mid', alpha=0.3, color='red')

    ax1.set_ylabel('Contagens / Probabilidade por Pulso')
    ax1.set_title('Espectro de Altura de Pulso (Simulação de Detector Real)')
    ax1.grid(True, which="both", ls="-", alpha=0.4)
    ax1.set_yscale('log')
    ax1.legend()


    ax2.step(energy_mid, fluxo_val, where='mid', color='blue', label='Fluxo de Fótons')
    ax2.fill_between(energy_mid, fluxo_val - fluxo_unc, fluxo_val + fluxo_unc, step='mid', alpha=0.3, color='blue')

    ax2.set_xlabel('Energia (eV)')
    ax2.set_ylabel('Fluxo (Partícula-cm / Fonte)')
    ax2.set_title('Espectro de Fluxo de Fótons no Volume')
    ax2.grid(True, which="both", ls="-", alpha=0.4)
    ax2.set_yscale('log')
    ax2.legend()

    plt.tight_layout()
    plt.savefig(f"h_cly={h_cly}.png",bbox_inches='tight', dpi=300)
    plt.savefig(f"h_cly={h_cly}.pdf",bbox_inches='tight') 
    #plt.show()