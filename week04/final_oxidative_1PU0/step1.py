import pandas as pd
from engine import AdvancedDockingSimulator

if __name__ == "__main__":
    TARGET_PDB = "1PU0"
    CANDIDATES = ["1P0F", "5OAT", "4I1F", "2JK4", "1J3S", "1G5M", "1F16", "1PAU", "1JXQ", "1DGF", "2F8A", "1QQ2", "4I5I", "3GLS", "4KBO", "1N0J", "1ERT", "2J3N", "2FLU", "1U6D", "3WN4", "3TQ6", "4BEJ", "5GO4", "6JFM", "1Z0Q", "2MZ7", "1LE2", "1TNF", "1ITB", "1ALU", "6NPY", "1IBC", "1SVC", "2YRQ", "1YES", "1S3X", "1I09", "1PIN", "2C2L"]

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

