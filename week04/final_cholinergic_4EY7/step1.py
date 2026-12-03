import pandas as pd
from engine import AdvancedDockingSimulator

if __name__ == "__main__":
    TARGET_PDB = "4EY7"
    CANDIDATES = ["1P0I", "1Z0Q", "1AAP", "1FKN", "5FN2", "1LE2", "7ZET", "5ELI", "1CR8", "1DMT", "2G47", "2MZ7", "1I09", "1H4L", "1SHF", "1PIN", "1YES", "1S3X", "1JFF", "1TUB", "1TNF", "1ITB", "1ALU", "1PK6", "2A73", "1BE9", "1BYN", "1KIL", "1SFC", "3B3Q", "3BIW", "5H8F", "3JPW", "1B8M", "1HCF", "1PU0", "1P0F", "1J3S", "1PAU", "1DGF"]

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

