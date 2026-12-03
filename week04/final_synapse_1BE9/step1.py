import pandas as pd
from engine import AdvancedDockingSimulator

if __name__ == "__main__":
    TARGET_PDB = "1BE9"
    CANDIDATES = ["1BYN", "1KIL", "1SFC", "3C98", "3B3Q", "3BIW", "5H8F", "3JPW", "3KG2", "2VZ6", "1PK8", "4JRA", "1B8M", "1HCF", "1HRE", "1Q3O", "1DDV", "3BXJ", "4X3H", "3K2M", "3LM9", "1CLL", "1AUI", "1H4L", "1SHF", "2MZ7", "1Z0Q", "1LE2", "1CR8", "2FIC", "3ZYK", "3WSY", "1JFF", "1TUB", "6CVN", "1TVO", "1FMO", "3O96", "1YES", "1S3X"]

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


