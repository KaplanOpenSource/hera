import { ButtonBase, Stack, Tooltip } from '@mui/material';
import { CopyProjectFolderButton } from './CopyProjectFolderButton';

// The explorer title: the text opens the project config, the icon copies the project folder.
export const ExplorerTitle = ({
  title,
  path,
  onOpenConfig,
}: {
  title: string,
  path?: string,
  onOpenConfig: () => void,
}) => {
  let folder = 'No project folder';
  if (path) {
    folder = `Project folder: ${path}`;
  }

  return (
    <Stack component="span" direction="row" alignItems="center" spacing={0.5}>
      <Tooltip title={<>Open project config<br />{folder}</>}>
        {/* A button, so a click on it does not clear the tree selection. */}
        <ButtonBase
          onClick={onOpenConfig}
          sx={{ font: 'inherit', letterSpacing: 'inherit', textTransform: 'inherit', color: 'inherit' }}
        >
          {title}
        </ButtonBase>
      </Tooltip>
      {path && <CopyProjectFolderButton path={path} />}
    </Stack>
  );
};
