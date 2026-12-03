import pandas as pd
from engine import AdvancedDockingSimulator

if __name__ == "__main__":
    TARGET_PDB = "2MZ7"
    CANDIDATES = ["1I09", "1H4L", "1SHF", "1TVO", "2HAK", "2VZ6", "2IE4", "1PIN", "1YES", "1S3X", "2C2L", "1JFF", "1TUB", "6CVN", "3E2U", "2VX3", "4TWC", "3O96", "1FMO", "5O3L", "1UK5", "2K3W", "5EDU", "4I5I", "2FIC", "1CLL", "1AUI", "1SFC", "1BYN", "1KIL", "1DN1", "1PK8", "1B8M", "1HCF", "1LE2", "7ZET", "5ELI", "1CR8", "1PAU", "1G5M"]

    print("[단계 1] 데이터 생성 및 CSV 저장 시작")
    engine = AdvancedDockingSimulator(TARGET_PDB)
    engine.fetch_structure()

    print(f"[*] {len(CANDIDATES)}개의 후보에 대해 계산 중...")
    results = []
    for name in CANDIDATES:
        energy = engine.calculate_energy(name)
        results.append({"Protein_ID": name, "Binding_Energy": energy})
    
    df = pd.DataFrame(results)
    df = df.sort_values(by="Binding_Energy").reset_index(drop=True)
    df['Rank'] = df.index + 1
    
    df.to_csv("docking_results.csv", index=False) 
    print("[+] 완료! 결과가 'docking_results.csv'에 저장되었습니다.")
