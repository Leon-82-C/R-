import csv
import requests

def run(array,org,filepath,plan):

    species_dict = {
        # 'Human':"hg38anset",
        'Human':"GCF_000001405.40",
        'Mouse':"mm10",
        'Rat':"ensRatNor",
        'dog':"ens79CanFam",
        'Cricetulus_griseus_chok1gshd':"GCA_900186095.1",
        'Chlorocebus_sabaeus':'chlSab2',
        'Zebrafish': "ensDanRer",
        'Pig': "ens95SusScr",
        'Chicken': "galGal5",
        'Capra_hircus': "refCapHir1",
        'Cricetulus_griseus_picr': "GCA_900186095.1",
        'sacCer3': 'sacCer3'
    }
    # response = requests.post('http://183.36.179.7:38001/task', json={'species': species_dict[org], 'seq': array, 'path1': '{}/gRNA{}.csv'.format(filepath, plan),'path2': '{}/gRNA{}_offtarget.csv'.format(filepath, plan), 'PAM': 'NGG'})
    response = requests.post('http://192.168.3.2:8001/task', json={'species': species_dict[org], 'seq': array, 'path1': '{}/gRNA{}.csv'.format(filepath, plan),'path2': '{}/gRNA{}_offtarget.csv'.format(filepath, plan), 'PAM': 'NGG'})

    if response.status_code != 200:
        print(array)
        raise Exception(response.json())
    results = response.json()

    with open('{}/gRNA{}.csv'.format(filepath, plan), 'w', encoding='utf-8', newline='') as aa:
        csv_writer = csv.writer(aa)
        csv_writer.writerows(results)
        print('gRNA文件写入完毕')
    
# if __name__ == '__main__':
#     array = 'TGCCACCGTGGGCCTTAATTGCAATAGCCATAGTCGCAGTCCTTTTAGTCCTGACCTGCTGCTTTTGTATCTGTAAGAAATGTTTGTTCAAAAAGAAAAACAAGAAGAAGGGAAAGGAAAAAGGAGGGAAGAATGCCATTAACATGAAAGATGTAAAAGACTTAGGGAAGACGATGAAAGATCAG'
#     run(array,'Human','/pyproject/www/AutoPlanSys/gene_img/6857',2)
    
    #array = #'ATTCTACTTTTCAACAATAATACATAAACATATTGGCTTGTGGTAGCAACACTATCATGGTATCACTAACGTAAAAGTTCCTCAATATTGCAATTTGCTTGAACGGATGCTATTTCAGAATATTTCGTACTTACACAGGCCATACATTAGAATAATATGTCACATCACTGTCGTAACACTCT'
    #run(array,'sacCer3','/home/janfer/桌面/',1)
