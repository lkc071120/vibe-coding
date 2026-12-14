"""
[핵심 요약: engine.py가 하는 일]
두 단백질이 서로 얼마나 단단하게 달라붙는지(결합 에너지)를 물리 법칙으로 계산합니다.

[부호(+ / -)의 의미]
- 마이너스(-) 값 = 서로 끌어당기는 힘 (안정적으로 결합함)
- 플러스(+) 값 = 서로 밀어내는 힘 (부딪히거나 반발해서 떨어지려 함)
-> 따라서 두 힘을 더했을 때 마이너스(-) 숫자가 클수록 결합력이 가장 강합니다!

[핵심 작동 5단계]
1. 데이터 추출: 단백질 3D 설계도(.pdb)에서 물 분자 같은 불순물을 빼고, 순수 단백질 원자의 위치·크기·전기 성질만 뽑아냅니다.
2. 표면 맞대기: 단백질의 평균 반지름을 재서, 두 단백질이 서로 파고들지 않고 겉면만 딱 맞닿도록 이동시킵니다.
3. 가까운 원자 고르기: 수천 개 원자 중 실제로 힘이 닿는 가까운(10Å 이내) 원자 짝꿍만 골라냅니다.
4. 두 가지 힘 더하기: 원자들이 밀고 당기는 힘(반데르발스 힘)과, 플러스·마이너스 전기가 밀고 당기는 힘(쿨롱 전기력)을 계산해 더합니다.
5. 최종 점수 출력: 합산된 결합 에너지를 내보냅니다.
"""

import ssl                             # 기능: 보안 인증서 검사 도구 / 의미: 연구실 리눅스 서버 접속 오류 방지
import os                              # 기능: 폴더·파일 관리 도구 / 의미: 다운받은 PDB 파일을 폴더에 저장
import numpy as np                     # 기능: 고속 수학 배열 도구 / 의미: 수천 개 원자의 3D 위치를 한 번에 빠르게 계산
from Bio.PDB import PDBParser, PDBList # 기능: 단백질 구조 분석 도구 / 의미: 실제 PDB 다운로드 및 원자 정보 추출
from scipy.spatial.distance import cdist # 기능: 표 형태 거리 계산 도구 / 의미: 느린 반복문 대신 표로 묶어 모든 원자 거리를 한 번에 측정

# 기능: 보안 인증서 검사 생략 / 의미: 리눅스 서버에서 PDB 파일 다운로드가 막히는 현상 방지
ssl._create_default_https_context = ssl._create_unverified_context


class AdvancedDockingSimulator:
    # [1단계 준비] 저장 폴더와 물리·화학 상수표를 미리 세팅합니다.
    def __init__(self, target_pdb_id, data_dir="pdb_files"):
        self.target_id = target_pdb_id.strip().upper()  # 기능: ID 대문자 통일 / 의미: 파일 이름 찾기 오류 방지
        self.data_dir = data_dir                        # 기능: 저장 폴더 지정 / 의미: 한 번 받은 파일을 저장해 재사용
        os.makedirs(self.data_dir, exist_ok=True)       # 기능: 폴더 자동 생성 / 의미: 파일 저장 공간 확보
        self.target_data = None                         # 기능: 빈 데이터 상자 / 의미: 질병 단백질 정보를 기억해 두는 곳

        # 기능: 아미노산 끝부분 원자의 전기 성질 표
        # 의미: 모든 원자에 점수를 주면 전기 힘이 20배나 뻥튀기되므로, 전기를 띠는 끝부분 대표 원자 1개에만 점수를 줌
        self.charged_atoms = {
            ('ARG', 'CZ'): 1.0, ('LYS', 'NZ'): 1.0, ('HIS', 'CE1'): 0.5,  # 플러스(+) 전기 아미노산
            ('ASP', 'CG'): -1.0, ('GLU', 'CD'): -1.0                      # 마이너스(-) 전기 아미노산
        }

        # 기능: 원소별 크기와 끌어당기는 힘의 세기 표
        # 의미: 탄소, 질소, 산소 등 원소 종류마다 크기와 당기는 힘이 다르므로 실제 실험 값을 적용
        self.element_params = {
            'C': (1.70, 0.15), 'N': (1.55, 0.18), 'O': (1.52, 0.20),
            'S': (1.80, 0.25), 'H': (1.20, 0.10), 'default': (1.50, 0.15)
        }

    # [2단계 다운로드] 4자리 PDB 코드로 실제 3D 구조 파일을 내려받습니다.
    def _download_pdb(self, pdb_id):
        pdb_id = pdb_id.strip().lower()
        path = os.path.join(self.data_dir, f"pdb{pdb_id}.ent")
        if not os.path.exists(path):  # 기능: 파일 유무 확인 / 의미: 이미 받은 파일은 다시 받지 않아 실행 속도 향상
            pdbl = PDBList(verbose=False)
            downloaded = pdbl.retrieve_pdb_file(pdb_id, pdir=self.data_dir, file_format="pdb")
            if downloaded and os.path.exists(downloaded):
                return downloaded
        return path if os.path.exists(path) else None

    # [3단계 데이터 추출] 3D 구조 파일에서 순수 단백질의 위치, 전기 성질, 반지름을 뽑아냅니다.
    def _parse_protein_data(self, pdb_path):
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('prot', pdb_path)  # 기능: PDB 파일 읽기 / 의미: 텍스트 설계도를 3D 구조 데이터로 변환
        coords, charges, sigmas, epsilons = [], [], [], []

        for model in structure:
            for chain in model:
                for residue in chain:
                    # 기능: 순수 아미노산이 아니면 건너뛰는 필터
                    # 의미: 단백질을 찍을 때 묻어 들어간 물 분자나 실험 약품을 빼야 단백질 크기와 결합력이 왜곡되지 않음
                    if residue.id[0] != ' ':
                        continue
                    res_name = residue.get_resname().strip()
                    for atom in residue:
                        atom_name = atom.get_name().strip()
                        elem = atom.element.strip() if atom.element else 'default'
                        
                        # 기능: 상수표에서 전기 성질과 크기 값 매칭 / 의미: 각 원자에 실제 물리·화학적 성질 부여
                        charge = self.charged_atoms.get((res_name, atom_name), 0.0)
                        sigma, epsilon = self.element_params.get(elem, self.element_params['default'])

                        coords.append(atom.get_coord())  # 기능: 3D 좌표 저장 / 의미: 원자의 입체 위치 기록
                        charges.append(charge)
                        sigmas.append(sigma)
                        epsilons.append(epsilon)

        coords = np.array(coords)
        # 기능: 단백질의 한가운데 중심점(center)과 회전 반경(rg_radius) 계산
        # 의미: 회전 반경은 울퉁불퉁한 단백질을 공 모양으로 어림잡아 잰 평균 반지름으로, 겹치지 않게 맞댈 거리를 구할 때 씀
        center = np.mean(coords, axis=0)
        rg_radius = np.sqrt(np.mean(np.sum((coords - center)**2, axis=1)))
        return coords, np.array(charges), np.array(sigmas), np.array(epsilons), center, rg_radius

    # [4단계 타깃 준비] step1.py에서 호출: 질병 단백질을 먼저 메모리에 올립니다.
    def fetch_structure(self):
        print(f"[*] 타깃 단백질({self.target_id}) 로드 중...")
        pdb_path = self._download_pdb(self.target_id)
        if not pdb_path:
            raise FileNotFoundError(f"타깃 PDB 다운로드 실패: {self.target_id}")
        self.target_data = self._parse_protein_data(pdb_path)
        print(f"[+] 타깃({self.target_id}) 로드 완료 (원자 {len(self.target_data[0])}개)")

    # [5단계 결합 에너지 계산] step1.py에서 호출: 후보 단백질과 맞대어 최종 결합력을 구합니다.
    def calculate_energy(self, candidate_pdb_id):
        try:
            if self.target_data is None:
                self.fetch_structure()

            cand_path = self._download_pdb(candidate_pdb_id)
            if not cand_path:
                print(f"  [오류] '{candidate_pdb_id}' 다운로드 실패")
                return 0.0

            coords_a, q_a, sig_a, eps_a, center_a, radius_a = self.target_data
            coords_b, q_b, sig_b, eps_b, center_b, radius_b = self._parse_protein_data(cand_path)

            # [과학 계산 1: 강체 표면 접촉 배치]
            # 기능: 후보 단백질 좌표를 두 단백질 반지름 합만큼 평행 이동
            # 의미: 두 단백질이 서로 파고들어 겹치는 충돌을 막고 겉면끼리만 딱 맞닿는 결합 상태를 만듦
            contact_distance = (radius_a + radius_b) * 1.1
            direction = center_b - center_a
            norm = np.linalg.norm(direction)
            direction = np.array([1.0, 0.0, 0.0]) if norm == 0 else direction / norm
            coords_b_shifted = coords_b - center_b + (center_a + direction * contact_distance)

            # [과학 계산 2: 가까운 경계면 원자 짝꿍 고르기]
            # 기능: SciPy 거리 계산(cdist)으로 10Å 이내의 가까운 원자 쌍만 추출
            # 의미: 느린 반복문 대신 표 계산으로 속도를 높이고, 실제로 힘이 닿는 접촉 부위 원자만 골라냄
            dist_matrix = cdist(coords_a, coords_b_shifted)
            idx_a, idx_b = np.where((dist_matrix > 0.1) & (dist_matrix < 10.0))
            if len(idx_a) == 0:
                return 0.0

            # 기능: 너무 가까운 원자 거리를 최소 한계선(2.5Å)으로 보정
            # 의미: 원자가 충돌 없이 가까워지는 최소 거리가 약 2.5Å이므로, 그 이하로 겹쳐 반발력이 무한대로 폭발하는 것 방지
            r_safe = np.maximum(dist_matrix[idx_a, idx_b], 2.5)

            # [과학 계산 3: 반데르발스 에너지 (원자 간 물리적 밀고 당기는 힘)]
            # 기능: 두 원자 사이의 거리에 따라 밀어내는 힘(+)과 끌어당기는 힘(-)을 동시에 계산
            # 의미: 원자가 너무 가까워 부딪히면 밀어내는(+) 값이 나오고, 적당한 거리로 맞닿으면 서로 끌어당기는(-) 값이 나옴
            sig = (sig_a[idx_a] + sig_b[idx_b]) / 2.0
            eps = np.sqrt(eps_a[idx_a] * eps_b[idx_b])
            vdw = np.sum(eps * ((sig / r_safe)**12 - 2.0 * (sig / r_safe)**6))

            # [과학 계산 4: 정전기적 에너지 (물 방해 효과를 반영한 쿨롱 전기력)]
            # 기능: 두 원자의 전기 성질(q_a × q_b)을 곱해 전기적 인력(-)과 척력(+)을 계산 (물 방해 효과 4r 반영)
            # 의미: 자석처럼 다른 극(+와 -)이 만나면 곱셈이 음수(-)가 되어 끌어당기고, 같은 극(+와 +, -와 -)이 만나면 양수(+)가 되어 밀어냄
            epsilon_r = 4.0 * r_safe
            elec = np.sum((332.0 * q_a[idx_a] * q_b[idx_b]) / (epsilon_r * r_safe))

            # 기능: 반데르발스 힘과 전기적 힘을 더해 소수점 둘째 자리까지 반환
            # 의미: 당기는 힘(-)과 밀어내는 힘(+)을 모두 합산한 최종 점수 (마이너스(-) 숫자가 클수록 강하게 결합함)
            return round(float(vdw + elec), 2)

        except Exception as e:
            print(f"  [계산 오류] {candidate_pdb_id} 처리 실패: {e}")
            return 0.0
