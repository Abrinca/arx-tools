from unittest import TestCase
import os
import tempfile
import logging
from arx_tools.init_folder_structure import init_folder_structure

logging.basicConfig(level=logging.INFO)


class Test(TestCase):
    def test_init_folder_structure(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        FOLDER_STRUCTURE = f'{tmp.name}/folder_structure'
        init_folder_structure(folder_structure_dir=FOLDER_STRUCTURE)

        for dir in [
            FOLDER_STRUCTURE,
            f'{FOLDER_STRUCTURE}/organisms',
            f'{FOLDER_STRUCTURE}/orthologs',
            f'{FOLDER_STRUCTURE}/annotation-descriptions',
            f'{FOLDER_STRUCTURE}/pathway-maps',
            f'{FOLDER_STRUCTURE}/pathway-maps/svg',
        ]:
            self.assertTrue(os.path.isdir(dir))

        for file in [
            f'{FOLDER_STRUCTURE}/annotations.json',
            f'{FOLDER_STRUCTURE}/annotation-descriptions/SL.tsv',
            f'{FOLDER_STRUCTURE}/annotation-descriptions/GO.tsv',
            f'{FOLDER_STRUCTURE}/annotation-descriptions/EC.tsv',
            f'{FOLDER_STRUCTURE}/annotation-descriptions/KG.tsv',
            f'{FOLDER_STRUCTURE}/annotation-descriptions/KR.tsv',
            f'{FOLDER_STRUCTURE}/pathway-maps/type_dictionary.json',
        ]:
            self.assertTrue(os.path.isfile(file), msg=f'File does not exist: {file=}')
