import pandas as pd
from engine import AdvancedDockingSimulator

if __name__ == "__main__":
    TARGET_PDB = "1TNF"
    CANDIDATES = ["1EXT", "3ALQ", "1ITB", "1ALU", "6NPY", "1UC6", "1IBC", "1PK6", "2A73", "1DOL", "5ELI", "5IHB", "2Z65", "1SVC", "2YRQ", "2ILK", "1KLA", "1FG9", "1B2T", "4XT1", "3KRW", "4Z82", "1P8V", "5IKR", "1NSI", "1Z0Q", "1LE2", "7ZET", "1CR8", "8E74", "1PAU", "1JXQ", "1G5M", "1F16", "1J3S", "2JK4", "1P0F", "1YES", "1S3X", "1I09"]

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


