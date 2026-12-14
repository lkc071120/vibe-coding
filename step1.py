import pandas as pd
from engine import AdvancedDockingSimulator

if __name__ == "__main__":
    TARGET_PDB = "1Z0Q"
    CANDIDATES = ["1AAP", "1FKN", "5FN2", "5FN3", "4R12", "5FN4", "1LE2", "5ELI", "7ZET", "8E74", "3WSY", "2FIC", "3ZYK", "2G47", "1DMT", "1CR8", "6BE6", "1F41", "1G96", "1BV8", "1O86", "3DWB", "1L6J", "3CJJ", "1N7D", "1AV1", "1IOJ", "1O8T", "1TNF", "1ITB", "1ALU", "1YES", "1S3X", "1PIN", "1I09", "1H4L", "1SHF", "1JFF", "1TUB", "3B3Q"]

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

