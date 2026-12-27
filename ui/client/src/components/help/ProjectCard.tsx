import { FolderOutlined } from '@mui/icons-material';
import { Box, ButtonBase, Typography } from '@mui/material';
import { useNavigate } from 'react-router-dom';
import { projectPath } from '../../shared/projectPath';
import { ProjectFolder } from '../../shared/types';
import { EMPTY_NAME_PROJECT } from '../../stores/useProjectStore';
import { FolderStateNote } from '../header/FolderStateNote';

// "1 document" or "3 documents".
const documentCountText = (count: number) => {
  if (count === 1) {
    return '1 document';
  }
  return `${count} documents`;
};

// One project: its name, files folder, document count, and a note about the folder. A click opens it.
export const ProjectCard = ({
  name,
  details,
}: {
  name: string,
  details?: ProjectFolder,
}) => {
  const navigate = useNavigate();

  return (
    <ButtonBase
      onClick={() => navigate(projectPath(name))}
      sx={{
        justifyContent: 'flex-start',
        alignItems: 'flex-start',
        textAlign: 'left',
        gap: 1.5,
        minWidth: 0,
        // Room for the details, so the cards do not jump when they arrive.
        minHeight: 96,
        p: 2,
        border: 1,
        borderColor: 'divider',
        borderRadius: 2,
        bgcolor: 'background.paper',
        transition: 'border-color 0.15s, box-shadow 0.15s',
        '&:hover, &:focus-visible': { borderColor: 'primary.main', boxShadow: 2 },
      }}
    >
      <FolderOutlined color="primary" />
      <Box sx={{ minWidth: 0, flex: 1 }}>
        <Typography noWrap title={name}>{name || EMPTY_NAME_PROJECT}</Typography>
        {details && (
          <>
            {details.filesDirectory && (
              // Right to left cuts the start of a long path, so its end stays in view.
              <Typography
                variant="body2"
                color="text.secondary"
                noWrap
                title={details.filesDirectory}
                sx={{ direction: 'rtl', textAlign: 'left' }}
              >
                <bdi dir="ltr">{details.filesDirectory}</bdi>
              </Typography>
            )}
            <Typography variant="body2" color="text.secondary">
              {documentCountText(details.documentCount)}
            </Typography>
            <FolderStateNote state={details.folderState} />
          </>
        )}
      </Box>
    </ButtonBase>
  );
};
