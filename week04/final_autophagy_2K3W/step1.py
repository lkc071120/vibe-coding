import pandas as pd
from engine import AdvancedDockingSimulator

if __name__ == "__main__":
    TARGET_PDB = "2K3W"
    CANDIDATES = ["1UBQ", "3VT9", "2ZJD", "4N3W", "5O3L", "1YES", "1S3X", "2C2L", "5EDU", "4I5I", "2MZ7", "1Z0Q", "1LE2", "7ZET", "5ELI", "8E74", "3WSY", "2FIC", "3ZYK", "1CR8", "1PU0", "1P0F", "5OAT", "4I1F", "2JK4", "1J3S", "1G5M", "1F16", "1PAU", "1JXQ", "1TNF", "6NPY", "1UC6", "1IBC", "2Z65", "1SVC", "2YRQ", "1BE9", "1BYN", "1PK8"]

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


