import pandas as pd
from engine import AdvancedDockingSimulator

if __name__ == "__main__":
    TARGET_PDB = "1LE2"
    CANDIDATES = ["1N7D", "1CR8", "1IJQ", "3A7Q", "5XJY", "8E74", "7R8D", "7ZET", "5ELI", "2OBD", "5TXF", "6E7K", "1AV1", "1BP1", "3F6K", "1L6J", "1IOJ", "1O8T", "2P4E", "3JD8", "1NEP", "2Q9F", "1AM9", "1HW8", "2Z65", "1Z0Q", "1AAP", "1FKN", "3WSY", "2FIC", "3ZYK", "2G47", "1DMT", "1TNF", "1ITB", "1ALU", "5IHB", "1PK6", "2A73", "1DOL"]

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


